#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
psd_csi.py — CsI 脉冲波形 PSD：上升时间法 + CFD 门控积分法，标准 pyROOT 交互显示。

读取 crush_t0csi_trace.cpp 生成的 t0csi_trace_XXXX.root（TTree "tree"）。
脚本运行时选择通道 index = 6 / 7 / 8（crush 阶段已只写入这三路），不对事件做额外筛选。

分析参数：
  - CsI 每个采样点 10 ns，总长 4000 点；
  - 基线 = 前 150 个采样平均；
  - 其余分析方法与 psd_cfd.py 一致：
      1) 峰定位：基线扣除后 argmax 得整数峰位 k，再在
         [k-PEAK_FIT_HALF, k+PEAK_FIT_HALF] 上做二次多项式拟合，解析求亚采样峰值；
      2) 上升时间：峰前 10% / 90% 过阈（线性插值定位 + 前后 10 点二次多项式拟合精化），
         rise_time = (t90 - t10) * 10 ns；
      3) CFD：阈值 T_cfd = f*A_max（f=0.2）峰前过阈点（同上精化）；
      4) 浮点窗积分（基线扣除后原波形）：
         Q_fast = [t_cfd, t_cfd+D_FAST]，Q_slow = [t_cfd+D_FAST, t_cfd+D_SLOW]；
      5) PID = 1 - Q_fast/(Q_fast+Q_slow) = Q_slow/(Q_fast+Q_slow)。

画布：
  c1（1×2）：上 = 逐事件原始波形；下 = 基线扣除波形 + 定位点（t10/t90/t_cfd/t_peak）标注；
  c2（1×2）：上 = 上升时间 vs 能量；下 = 积分比值 (PID) vs 能量。

交互：回车=下一个，p=上一个，q=退出，数字=跳到指定有效事件序号。

依赖：ROOT (pyROOT) + numpy；需要在带 X 显示的终端运行（如 WSL）。

运行示例：
  python3 psd_csi.py --run 1234 --channel 6
  python3 psd_csi.py --file /mnt/d/.../t0csi_trace_1234.root --channel 7
"""

import os
import sys
import math
import argparse
import select

import numpy as np

import ROOT

# 交互模式：不要 SetBatch(True)
ROOT.gStyle.SetOptStat(0)

# ---------------------------------------------------------------------------
# 可调参数（集中在此，便于调整）
# ---------------------------------------------------------------------------
SAMPLE_NS = 10.0         # CsI 采样间隔 (ns)
N_BASELINE = 150         # 基线：前 N 个采样平均

RISE_LOW_FRAC = 0.10     # 上升时间下限（峰值比例）
RISE_HIGH_FRAC = 0.80    # 上升时间上限（峰值比例）
CFD_FRAC = 0.20          # CFD 恒定比例
PEAK_FIT_HALF = 100      # 二次多项式拟合半宽（峰位 ± 该值）
CROSS_FIT_HALF = 10      # 过阈精化：插值结果前后各取 10 点做二次多项式拟合

D_FAST = 150             # 快积分窗宽（采样点数）
D_SLOW = 350             # 慢积分窗终点（采样点数）

MAX_SAMPLES = 4000       # 单条波形最大采样数（CsI 总长 4000 点）

# 直方图 / 图轴范围
ENERGY_MAX = 65536.0     # 能量轴上限 (ADC)
RISE_MAX_NS = 2500.0     # 上升时间轴上限 (ns)
PID_MIN = 0.0            # PID 轴下限
PID_MAX = 1.0            # PID 轴上限


# ---------------------------------------------------------------------------
# 波形分析核心（与 psd_cfd.py 一致）
# ---------------------------------------------------------------------------
def quad_poly_peak(xs, ys):
    """
    对 (xs, ys) 做二次多项式最小二乘拟合，解析求亚采样峰值。

    返回 (x_peak, y_peak)。数据点 < 3 时退化为 argmax。
    """
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    n = len(xs)
    if n < 3:
        i = int(np.argmax(ys))
        return float(xs[i]), float(ys[i])

    # 二次多项式最小二乘：p(x) = a2*x^2 + a1*x + a0
    a2, a1, a0 = np.polyfit(xs, ys, 2)

    def poly(x):
        return (a2 * x + a1) * x + a0

    # 全局极大：端点 + 顶点（p'(x)=0，且二阶导 2*a2 < 0 取极大值）
    x_min = float(xs[0])
    x_max = float(xs[-1])
    best_x = x_min
    best_y = float(poly(x_min))
    y_last = float(poly(x_max))
    if y_last > best_y:
        best_x = x_max
        best_y = y_last

    if abs(a2) > 1e-14:
        xv = -a1 / (2.0 * a2)
        if x_min <= xv <= x_max and a2 < 0.0:  # 仅保留极大值
            yv = float(poly(xv))
            if yv > best_y:
                best_x = xv
                best_y = yv

    return best_x, best_y


def find_crossing(sig, target, i_from):
    """从 i_from 向下（向前）找上升沿上越过 target 的位置，线性插值。"""
    i = min(int(math.floor(i_from)), sig.size - 1)
    for j in range(i, 0, -1):
        if sig[j - 1] < target <= sig[j]:
            y0, y1 = sig[j - 1], sig[j]
            frac = (target - y0) / (y1 - y0) if y1 != y0 else 0.0
            return (j - 1) + frac
    if sig[0] >= target:
        return 0.0
    return None


def refine_crossing(sig, target, x_approx):
    """
    以线性插值结果 x_approx 为中心，前后各取 CROSS_FIT_HALF 点做二次多项式拟合，
    解 p(x)=target 求精确过阈位置。

    返回精确过阈位置；无法拟合/无有效根时回退到 x_approx。
    """
    if x_approx is None:
        return None
    n = sig.size
    i0 = int(math.floor(x_approx))
    lo = max(0, i0 - CROSS_FIT_HALF)
    hi = min(n - 1, i0 + CROSS_FIT_HALF)
    if hi - lo + 1 < 3:
        return x_approx

    xs = np.arange(lo, hi + 1, dtype=np.float64)
    ys = sig[lo:hi + 1]
    a2, a1, a0 = np.polyfit(xs, ys, 2)

    # 解二次方程 a2*x^2 + a1*x + (a0 - target) = 0
    c = a0 - target
    best = None
    best_d = None
    if abs(a2) > 1e-14:
        disc = a1 * a1 - 4.0 * a2 * c
        if disc >= 0.0:
            sq = math.sqrt(disc)
            for xr in ((-a1 + sq) / (2.0 * a2), (-a1 - sq) / (2.0 * a2)):
                if lo <= xr <= hi:
                    d = abs(xr - x_approx)
                    if best_d is None or d < best_d:
                        best_d = d
                        best = xr
    elif abs(a1) > 1e-14:
        xr = -c / a1
        if lo <= xr <= hi:
            best = xr
    return best if best is not None else x_approx


def window_integral(w, t_start, t_end):
    """浮点窗积分（边界按小数线性加权），使用基线扣除后波形 w。"""
    n = w.size
    t_start = max(0.0, t_start)
    t_end = min(float(n - 1), t_end)
    if t_end <= t_start:
        return 0.0
    ia = int(math.floor(t_start))
    ib = int(math.floor(t_end))
    fa = t_start - ia
    fb = t_end - ib
    if ia == ib:
        return float(w[ia]) * (t_end - t_start)
    s = float(w[ia]) * (1.0 - fa)
    if ib > ia + 1:
        s += float(w[ia + 1:ib].sum())
    s += float(w[ib]) * fb
    return s


def analyze_event(samples):
    """
    单个 CsI 事件的 PSD 分析（上升时间 + CFD 门控积分）。

    步骤：
      1. 基线：前 N_BASELINE 个采样平均（CsI 取 150 点）；
      2. 扣基线得原波形 sig，argmax 得整数峰位 k；
      3. [k-PEAK_FIT_HALF, k+PEAK_FIT_HALF] 二次多项式拟合 → 亚采样峰 t_peak / A_max；
      4. 峰前 10%/90% 过阈（线性插值定位 + 前后 10 点二次多项式拟合精化）
         → rise_time = (t90-t10)*10 ns；
      5. CFD 过阈 t_cfd = f*A_max 在峰前的过阈点（同上精化）；
      6. 浮点窗积分（基线扣除后波形）：Q_fast=[t_cfd, t_cfd+D_FAST]，
         Q_slow=[t_cfd+D_FAST, t_cfd+D_SLOW]；
      7. PID = 1 - Q_fast/(Q_fast+Q_slow)。
    """
    x = np.asarray(samples, dtype=np.float64)
    n = x.size
    if n < 3:
        return None

    nbase = min(N_BASELINE, n)
    baseline = float(x[:nbase].mean())
    sig = x - baseline

    k = int(np.argmax(sig))
    if k <= 0 or sig[k] <= 0.0:
        return None

    lo = max(0, k - PEAK_FIT_HALF)
    hi = min(n - 1, k + PEAK_FIT_HALF)
    xs_fit = np.arange(lo, hi + 1, dtype=np.float64)
    ys_fit = sig[lo:hi + 1]
    t_peak, peak_amp = quad_poly_peak(xs_fit, ys_fit)
    if peak_amp <= 0.0:
        return None

    t10 = refine_crossing(sig, RISE_LOW_FRAC * peak_amp,
                          find_crossing(sig, RISE_LOW_FRAC * peak_amp, t_peak))
    t90 = refine_crossing(sig, RISE_HIGH_FRAC * peak_amp,
                          find_crossing(sig, RISE_HIGH_FRAC * peak_amp, t_peak))
    if t10 is None or t90 is None or t90 <= t10:
        return None
    rise_ns = (t90 - t10) * SAMPLE_NS

    t_cfd = refine_crossing(sig, CFD_FRAC * peak_amp,
                            find_crossing(sig, CFD_FRAC * peak_amp, t_peak))
    if t_cfd is None:
        return None

    q_fast = window_integral(sig, t_cfd, t_cfd + D_FAST)
    q_slow = window_integral(sig, t_cfd + D_FAST, t_cfd + D_SLOW)
    q_total = q_fast + q_slow
    if q_total == 0.0:
        return None
    pid = 1.0 - q_fast / q_total  # = Q_slow/(Q_fast+Q_slow)

    return {
        "n": n,
        "baseline": baseline,
        "sig": sig,
        "k": k,
        "t_peak": t_peak,
        "peak_amp": peak_amp,
        "t10": t10,
        "t90": t90,
        "t_cfd": t_cfd,
        "rise_ns": rise_ns,
        "q_fast": q_fast,
        "q_slow": q_slow,
        "pid": pid,
    }


def draw_vline(x, ymin, ymax, color, label=None):
    """在当前 pad 上画一条竖直标注线（可带文字），返回对象列表以保持引用。"""
    objs = []
    ln = ROOT.TLine(x, ymin, x, ymax)
    ln.SetLineColor(color)
    ln.SetLineWidth(2)
    ln.Draw("SAME")
    objs.append(ln)
    if label is not None:
        tt = ROOT.TText(x, ymax - 0.06 * (ymax - ymin), label)
        tt.SetTextColor(color)
        tt.SetTextSize(0.03)
        tt.SetTextAlign(12)
        tt.Draw("SAME")
        objs.append(tt)
    return objs


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="CsI 波形 PSD（上升时间 + CFD 门控积分）交互显示")
    ap.add_argument("--file", default=None,
                    help="t0csi_trace root 文件完整路径")
    ap.add_argument("--base-dir", default="/mnt/d/ubuntu_codes/jinr/data/PSD",
                    help="t0csi_trace root 文件所在目录")
    ap.add_argument("--run", type=int, default=None,
                    help="run 号（生成 t0csi_trace_XXXX.root）")
    ap.add_argument("--channel", type=int, choices=[6, 7, 8], default=None,
                    help="通道 index（6/7/8）；不填则在运行时交互选择")
    ap.add_argument("--max-events", type=int, default=None,
                    help="调试用：最多处理的事件数（不填=全部）")
    args = ap.parse_args()

    # ---- 确定数据文件路径 ----
    if args.file:
        path = args.file
    elif args.run is not None:
        path = os.path.join(args.base_dir, f"t0csi_trace_{args.run:04d}.root")
    else:
        raise SystemExit("请提供 --file 或 --run")
    if not os.path.exists(path):
        raise SystemExit(f"找不到数据文件: {path}")

    # ---- 运行时选择通道 ----
    channel = args.channel
    if channel is None:
        s = input("选择通道 index (6/7/8): ").strip()
        try:
            channel = int(s)
        except ValueError:
            raise SystemExit(f"无效通道: {s}")
    if channel not in (6, 7, 8):
        raise SystemExit("通道必须是 6/7/8")
    print(f"通道 index = {channel}")

    # ---- 打开树 ----
    tf = ROOT.TFile(path)
    tree = tf.Get("tree")
    if not tree:
        raise SystemExit("找不到 TTree 'tree'")

    for b in ("index", "energy", "slength", "samples"):
        if not tree.GetBranch(b):
            raise SystemExit(f"树缺少分支 '{b}'")

    # ---- 设置分支地址（变长数组 samples[slength]/s） ----
    index = np.zeros(1, dtype=np.int32)
    energy = np.zeros(1, dtype=np.int32)
    slength = np.zeros(1, dtype=np.int32)
    samples = np.zeros(MAX_SAMPLES, dtype=np.uint16)

    tree.SetBranchAddress("index", index)
    tree.SetBranchAddress("energy", energy)
    tree.SetBranchAddress("slength", slength)
    tree.SetBranchAddress("samples", samples)

    n_total = int(tree.GetEntries())
    if args.max_events is not None:
        n_total = min(n_total, args.max_events)
    print(f"总 entry 数: {n_total}")

    # ---- 关联图直方图 ----
    hRise = ROOT.TH2D("hRise",
                      "Rise time vs Energy;Energy (ADC);Rise time (ns)",
                      1000, 0, ENERGY_MAX, 500, 0, RISE_MAX_NS)
    hRise.SetDirectory(0)

    hPid = ROOT.TH2D("hPid",
                     "PID vs Energy;Energy (ADC);PID = 1 - Q_fast/(Q_fast+Q_slow)",
                     1000, 0, ENERGY_MAX, 1000, PID_MIN, PID_MAX)
    hPid.SetDirectory(0)

    good_entries = []
    ana_list = []
    n_valid = 0

    report_every = 100000
    for i in range(n_total):
        tree.GetEntry(i)
        if int(index[0]) != channel:
            continue
        L = int(slength[0])
        if L <= 0:
            continue

        s = np.asarray(samples[:L], dtype=np.float64)
        res = analyze_event(s)
        if res is None:
            continue

        en = float(energy[0])
        n_valid += 1
        good_entries.append(i)
        ana_list.append({
            "energy": en,
            "n": res["n"],
            "baseline": res["baseline"],
            "k": res["k"],
            "t_peak": res["t_peak"],
            "peak_amp": res["peak_amp"],
            "t10": res["t10"],
            "t90": res["t90"],
            "t_cfd": res["t_cfd"],
            "rise_ns": res["rise_ns"],
            "q_fast": res["q_fast"],
            "q_slow": res["q_slow"],
            "pid": res["pid"],
        })

        hRise.Fill(en, res["rise_ns"])
        hPid.Fill(en, res["pid"])

        if (i + 1) % report_every == 0:
            print(f"  processed {i + 1}/{n_total}, valid={n_valid}", flush=True)

    print(f"\n有效分析事件数: {n_valid}")
    if n_valid == 0:
        raise SystemExit("没有有效事件，请检查数据路径 / 通道 / 参数。")

    # ---- 画布 ----
    c1 = ROOT.TCanvas("c1", "Single event waveform", 1200, 700)
    c1.Divide(1, 2)
    c2 = ROOT.TCanvas("c2", "Rise time / PID vs energy", 1200, 700)
    c2.Divide(1, 2)

    # 单个事件波形图
    gWave = ROOT.TGraph()
    gWave.SetName("gWave")
    gWave.SetLineColor(ROOT.kBlue)
    gWave.SetLineWidth(1)

    gSig = ROOT.TGraph()
    gSig.SetName("gSig")
    gSig.SetLineColor(ROOT.kRed)
    gSig.SetLineWidth(1)

    # 当前事件在关联图中的标记
    mRise = ROOT.TMarker(0, 0, 29)
    mRise.SetMarkerColor(ROOT.kRed)
    mRise.SetMarkerSize(2.0)
    mPid = ROOT.TMarker(0, 0, 29)
    mPid.SetMarkerColor(ROOT.kRed)
    mPid.SetMarkerSize(2.0)

    # ---- 交互扫描 ----
    cur = 0
    done = False
    keep = []

    while not done and 0 <= cur < len(good_entries):
        del keep[:]

        raw_entry = good_entries[cur]
        a = ana_list[cur]

        tree.GetEntry(raw_entry)
        L = int(slength[0])
        s = np.asarray(samples[:L], dtype=np.float64)
        res = analyze_event(s)
        if res is None:  # 理论上不会发生
            cur += 1
            continue

        # ---- 构建单个事件波形图 ----
        gWave.Set(0)
        for j in range(res["n"]):
            gWave.SetPoint(gWave.GetN(), j, s[j])
        gWave.SetTitle(
            f"Evt {cur}/{len(good_entries) - 1} "
            f"(raw {raw_entry}, E={a['energy']:.0f});Sample index;ADC")

        gSig.Set(0)
        for j in range(res["n"]):
            gSig.SetPoint(gSig.GetN(), j, res["sig"][j])
        gSig.SetTitle(
            "Baseline-subtracted waveform;Sample index;ADC")

        # 当前事件在关联图中的坐标
        mRise.SetX(a["energy"]); mRise.SetY(a["rise_ns"])
        mPid.SetX(a["energy"]); mPid.SetY(a["pid"])

        # ================= c1 =================
        c1.cd(1)
        c1.GetPad(1).SetGrid()
        gWave.Draw("AL")

        c1.cd(2)
        c1.GetPad(2).SetGrid()
        gSig.Draw("AL")
        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()
        for kk, color, label in [
            (res["t10"], ROOT.kOrange + 2, f"t10={res['t10']:.1f} ({RISE_LOW_FRAC*100:.0f}%)"),
            (res["t90"], ROOT.kMagenta + 2, f"t90={res['t90']:.1f} ({RISE_HIGH_FRAC*100:.0f}%)"),
            (res["t_cfd"], ROOT.kRed, f"t_cfd={res['t_cfd']:.1f} ({CFD_FRAC*100:.0f}%)"),
            (res["t_peak"], ROOT.kGreen + 2, f"t_peak={res['t_peak']:.1f}"),
        ]:
            if 0 <= kk < res["n"]:
                keep.extend(draw_vline(kk, ymin, ymax, color, label))
        c1.Update()

        # ================= c2 =================
        c2.cd(1)
        c2.GetPad(1).SetGrid()
        hRise.Draw("COLZ")
        mRise.Draw("SAME")

        c2.cd(2)
        c2.GetPad(2).SetGrid()
        hPid.Draw("COLZ")
        mPid.Draw("SAME")
        c2.Update()

        # ---- 交互：非阻塞读取命令 ----
        sys.stdout.write(
            f"\n[Evt {cur}/{len(good_entries) - 1}] "
            f"回车=下一个, p=上一个, q=退出, 数字=跳到该有效事件序号: ")
        sys.stdout.flush()

        got = None
        while got is None:
            ROOT.gSystem.ProcessEvents()
            if c1.IsZombie() or c2.IsZombie():
                got = "q"
                break
            r, _, _ = select.select([sys.stdin], [], [], 0.1)
            if r:
                got = sys.stdin.readline().strip()

        tok = got.strip()
        if tok in ("q", "Q"):
            done = True
        elif tok in ("p", "P"):
            if cur > 0:
                cur -= 1
            else:
                print("(already at first event)")
        elif tok == "":
            cur += 1
        else:
            try:
                v = int(tok)
                if 0 <= v < len(good_entries):
                    cur = v
                else:
                    print(f"Invalid event index: {tok} "
                          f"(range 0..{len(good_entries) - 1})")
            except ValueError:
                print(f"Unknown command: {tok}")

    print("\nDone.")


if __name__ == "__main__":
    main()