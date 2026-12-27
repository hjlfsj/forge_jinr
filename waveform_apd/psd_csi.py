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
  c1（1×2）：上 = 逐事件原始波形（标注上升时间起止 t10/t90、峰值 t_peak + 峰值二次拟合曲线）；
             下 = 基线扣除波形（标注积分起点 t_cfd、过阈精化二次拟合曲线、快/慢两个积分终止区域）；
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
import re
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
CFD_FRAC = 0.10          # CFD 恒定比例
PEAK_FIT_HALF = 100      # 二次多项式拟合半宽（峰位 ± 该值）
CROSS_FIT_HALF = 10      # 过阈精化：插值结果前后各取 10 点做二次多项式拟合

D_FAST = 150           # 快积分窗宽（采样点数）
D_SLOW = 350             # 慢积分窗终点（采样点数）

MAX_SAMPLES = 4000       # 单条波形最大采样数（CsI 总长 4000 点）
MAX_CH_EVENTS = 100000   # 默认只读取所选通道的前 N 个事件

# 直方图 / 图轴范围
ENERGY_MAX = 60000.0     # 能量轴上限 (keV，刻度后)
RISE_MAX_NS = 2500.0     # 上升时间轴上限 (ns)
PID_MIN = 0.0            # PID 轴下限
PID_MAX = 1.0            # PID 轴上限

# 能量刻度系数 E_keV = k * ADC + b（用户提供）
CALIB = {
    6: (1.61514809, 1383.69196817),   # ch6：k (keV/ch), b (keV)
    7: (1.93843417, 1663.82416296),   # ch7：k (keV/ch), b (keV)
}

CUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cut")  # TCutG 宏文件目录
GAMMA_CUT = "gamma_cut"  # gamma cut 文件名（不含 .C）
ALPHA_CUT = "alpha_cut"  # alpha cut 文件名（不含 .C）


# ---------------------------------------------------------------------------
# Cut 文件解析（解析 TCutG 宏并重建 ROOT.TCutG 对象）
# ---------------------------------------------------------------------------
def load_cut(name, path, xk=1.0, xb=0.0):
    """解析 ROOT 生成的 TCutG 宏文件，返回重建的 ROOT.TCutG 对象。

    xk/xb 用于把 x 坐标（ADC 能量）转换为 keV：x_keV = xk*x_ADC + xb。
    """
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            m = re.search(
                r"SetPoint\(\s*\d+\s*,\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)",
                line,
            )
            if m:
                pts.append((float(m.group(1)), float(m.group(2))))
    if len(pts) < 3:
        raise SystemExit(f"cut 文件 {path} 顶点不足: {len(pts)}")

    if np.allclose(pts[0], pts[-1]):
        pts = pts[:-1]

    cut = ROOT.TCutG(name, len(pts))
    for i, (x, y) in enumerate(pts):
        cut.SetPoint(i, xk * x + xb, y)
    return cut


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


def poly_fit_quad(xs, ys):
    """二次多项式最小二乘拟合，返回 (a2, a1, a0)；点数 < 3 返回 None。"""
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    if len(xs) < 3:
        return None
    a2, a1, a0 = np.polyfit(xs, ys, 2)
    return a2, a1, a0


def crossing_window(sig, x_approx):
    """过阈精化使用的局部拟合窗口 [lo, hi]；点数不足返回 None。"""
    if x_approx is None:
        return None
    n = sig.size
    i0 = int(math.floor(x_approx))
    lo = max(0, i0 - CROSS_FIT_HALF)
    hi = min(n - 1, i0 + CROSS_FIT_HALF)
    if hi - lo + 1 < 3:
        return None
    return lo, hi


def crossing_fit(sig, x_approx):
    """返回过阈精化窗口的二次拟合 (lo, hi, coeffs)；失败返回 None。"""
    w = crossing_window(sig, x_approx)
    if w is None:
        return None
    lo, hi = w
    xs = np.arange(lo, hi + 1, dtype=np.float64)
    ys = sig[lo:hi + 1]
    coeffs = poly_fit_quad(xs, ys)
    if coeffs is None:
        return None
    return lo, hi, coeffs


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
    w = crossing_window(sig, x_approx)
    if w is None:
        return x_approx
    lo, hi = w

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
    peak_coeffs = poly_fit_quad(xs_fit, ys_fit)

    t10_approx = find_crossing(sig, RISE_LOW_FRAC * peak_amp, t_peak)
    t10 = refine_crossing(sig, RISE_LOW_FRAC * peak_amp, t10_approx)
    t10_fit = crossing_fit(sig, t10_approx)

    t90_approx = find_crossing(sig, RISE_HIGH_FRAC * peak_amp, t_peak)
    t90 = refine_crossing(sig, RISE_HIGH_FRAC * peak_amp, t90_approx)
    t90_fit = crossing_fit(sig, t90_approx)

    if t10 is None or t90 is None or t90 <= t10:
        return None
    rise_ns = (t90 - t10) * SAMPLE_NS

    t_cfd_approx = find_crossing(sig, CFD_FRAC * peak_amp, t_peak)
    t_cfd = refine_crossing(sig, CFD_FRAC * peak_amp, t_cfd_approx)
    t_cfd_fit = crossing_fit(sig, t_cfd_approx)
    if t_cfd is None:
        return None

    q_fast_end = t_cfd + D_FAST
    q_slow_end = t_cfd + D_SLOW
    q_fast = window_integral(sig, t_cfd, q_fast_end)
    q_slow = window_integral(sig, q_fast_end, q_slow_end)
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
        "peak_lo": lo,
        "peak_hi": hi,
        "peak_coeffs": peak_coeffs,
        "t10": t10,
        "t90": t90,
        "t10_fit": t10_fit,
        "t90_fit": t90_fit,
        "t_cfd": t_cfd,
        "t_cfd_fit": t_cfd_fit,
        "rise_ns": rise_ns,
        "q_fast": q_fast,
        "q_slow": q_slow,
        "q_fast_end": q_fast_end,
        "q_slow_end": q_slow_end,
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


def make_fit_graph(lo, hi, coeffs, y_off=0.0):
    """根据二次多项式系数在 [lo, hi] 上构造拟合曲线 TGraph（可加 y 偏移）。"""
    g = ROOT.TGraph()
    g.Set(0)
    if coeffs is None:
        return g
    a2, a1, a0 = coeffs
    for xv in range(int(lo), int(hi) + 1):
        g.SetPoint(g.GetN(), float(xv), (a2 * xv + a1) * xv + a0 + y_off)
    return g


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="CsI 波形 PSD（上升时间 + CFD 门控积分）交互显示")
    ap.add_argument("--file", default=None,
                    help="t0csi_trace root 文件完整路径")
    ap.add_argument("--base-dir", default="/mnt/d/ubuntu_codes/jinr/data/PSD/wave_csi",
                    help="t0csi_trace root 文件所在目录")
    ap.add_argument("--run", type=int, default=None,
                    help="run 号（生成 t0csi_trace_XXXX.root）")
    ap.add_argument("--channel", type=int, choices=[6, 7, 8], default=None,
                    help="通道 index（6/7/8）；不填则在运行时交互选择")
    ap.add_argument("--max-events", type=int, default=MAX_CH_EVENTS,
                    help="所选通道最多读取的事件数（默认 100000；设为 0 或负数表示不限制）")
    ap.add_argument("--cut-dir", default=CUT_DIR,
                    help="TCutG 宏文件所在目录（gamma_cut.C / alpha_cut.C）")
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

    # ---- 能量刻度 E_keV = k * ADC + b ----
    cal_k, cal_b = CALIB.get(channel, (1.0, 0.0))
    if channel in CALIB:
        print(f"能量刻度: E_keV = {cal_k} * ADC + {cal_b}")
    else:
        print(f"通道 {channel} 无刻度系数，能量保持 ADC")

    # ---- 加载 cut（gamma_cut / alpha_cut，作用于 Rise time vs Energy 平面） ----
    p_gamma = os.path.join(args.cut_dir, GAMMA_CUT + ".C")
    p_alpha = os.path.join(args.cut_dir, ALPHA_CUT + ".C")
    if not os.path.exists(p_gamma):
        raise SystemExit(f"找不到 cut 文件: {p_gamma}")
    if not os.path.exists(p_alpha):
        raise SystemExit(f"找不到 cut 文件: {p_alpha}")
    gamma_cut = load_cut(GAMMA_CUT, p_gamma, cal_k, cal_b)
    alpha_cut = load_cut(ALPHA_CUT, p_alpha, cal_k, cal_b)
    print(f"加载 cut gamma_cut: {gamma_cut.GetN()} 个顶点")
    print(f"加载 cut alpha_cut: {alpha_cut.GetN()} 个顶点")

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
    max_ch_events = args.max_events
    print(f"总 entry 数: {n_total}")
    if max_ch_events is not None and max_ch_events > 0:
        print(f"所选通道最多读取 {max_ch_events} 个事件")
    else:
        print("所选通道事件数不限")

    # ---- 关联图直方图 ----
    hRise = ROOT.TH2D("hRise",
                      "Rise time vs Energy;Energy (keV);Rise time (ns)",
                      1000, 0, 20000, 500, 0, RISE_MAX_NS)
    hRise.SetDirectory(0)

    hPid = ROOT.TH2D("hPid",
                     "PID vs Energy;Energy (keV);PID = 1 - Q_fast/(Q_fast+Q_slow)",
                     1000, 0, 20000, 1000, PID_MIN, PID_MAX)
    hPid.SetDirectory(0)

    # ---- 能谱（c3：总 / gamma_cut / alpha_cut） ----
    hTotalEn = ROOT.TH1D("hTotalEn", "Total energy spectrum;Energy (keV);Counts",
                         1000, 0, 20000)
    hTotalEn.SetDirectory(0)

    hGammaEn = ROOT.TH1D("hGammaEn", "Energy spectrum in gamma_cut;Energy (keV);Counts",
                         1000, 0, 20000)
    hGammaEn.SetLineColor(ROOT.kRed)
    hGammaEn.SetDirectory(0)

    hAlphaEn = ROOT.TH1D("hAlphaEn", "Energy spectrum in alpha_cut;Energy (keV);Counts",
                         1000, 0, 20000)
    hAlphaEn.SetLineColor(ROOT.kBlue)
    hAlphaEn.SetDirectory(0)

    good_entries = []
    ana_list = []
    n_valid = 0

    report_every = 100000
    ch_count = 0  # 已读取的所选通道事件数
    for i in range(n_total):
        tree.GetEntry(i)
        if int(index[0]) != channel:
            continue
        if max_ch_events is not None and max_ch_events > 0 and ch_count >= max_ch_events:
            break
        ch_count += 1
        L = int(slength[0])
        if L <= 0:
            continue

        s = np.asarray(samples[:L], dtype=np.float64)
        res = analyze_event(s)
        if res is None:
            continue

        en = cal_k * float(energy[0]) + cal_b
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

        hTotalEn.Fill(en)
        if gamma_cut.IsInside(en, res["rise_ns"]):
            hGammaEn.Fill(en)
        if alpha_cut.IsInside(en, res["rise_ns"]):
            hAlphaEn.Fill(en)

        if (i + 1) % report_every == 0:
            print(f"  processed {i + 1}/{n_total}, ch_events={ch_count}, valid={n_valid}", flush=True)

    print(f"\n有效分析事件数: {n_valid}")
    if n_valid == 0:
        raise SystemExit("没有有效事件，请检查数据路径 / 通道 / 参数。")

    # ---- 画布 ----
    c1 = ROOT.TCanvas("c1", "Single event waveform", 1200, 700)
    c1.Divide(1, 2)
    c2 = ROOT.TCanvas("c2", "Rise time / PID vs energy", 1200, 700)
    c2.Divide(1, 2)

    # ---- c3：能谱（1×3：总 / gamma_cut / alpha_cut） ----
    c3 = ROOT.TCanvas("c3", "Energy spectra", 900, 900)
    c3.Divide(1, 3)
    c3.cd(1)
    c3.GetPad(1).SetGrid()
    hTotalEn.Draw("HIST")
    c3.cd(2)
    c3.GetPad(2).SetGrid()
    hGammaEn.Draw("HIST")
    c3.cd(3)
    c3.GetPad(3).SetGrid()
    hAlphaEn.Draw("HIST")
    c3.Update()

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
            f"(raw {raw_entry}, E={a['energy']:.0f} keV);Sample index;ADC")

        gSig.Set(0)
        for j in range(res["n"]):
            gSig.SetPoint(gSig.GetN(), j, res["sig"][j])
        gSig.SetTitle(
            "Baseline-subtracted waveform;Sample index;ADC")

        # 当前事件在关联图中的坐标
        mRise.SetX(a["energy"]); mRise.SetY(a["rise_ns"])
        mPid.SetX(a["energy"]); mPid.SetY(a["pid"])

        # ================= c1 上：原始波形 =================
        c1.cd(1)
        c1.GetPad(1).SetGrid()
        gWave.Draw("AL")

        # 峰值二次多项式拟合曲线（拟合在扣基线波形上，此处加回基线还原到原始坐标）
        gf_peak = make_fit_graph(res["peak_lo"], res["peak_hi"],
                                 res["peak_coeffs"], y_off=res["baseline"])
        gf_peak.SetLineColor(ROOT.kCyan + 2)
        gf_peak.SetLineWidth(2)
        gf_peak.Draw("SAME L")
        keep.append(gf_peak)

        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()
        for kk, color, label in [
            (res["t10"], ROOT.kOrange + 2, f"t10={res['t10']:.1f} (rise start {RISE_LOW_FRAC*100:.0f}%)"),
            (res["t90"], ROOT.kMagenta + 2, f"t90={res['t90']:.1f} (rise end {RISE_HIGH_FRAC*100:.0f}%)"),
            (res["t_peak"], ROOT.kGreen + 2, f"t_peak={res['t_peak']:.1f} (peak)"),
        ]:
            if 0 <= kk < res["n"]:
                keep.extend(draw_vline(kk, ymin, ymax, color, label))

        # ================= c1 下：扣基线波形 =================
        c1.cd(2)
        c1.GetPad(2).SetGrid()
        gSig.Draw("AL")
        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()

        q_start = res["t_cfd"]
        q_fast_end = res["q_fast_end"]
        q_slow_end = res["q_slow_end"]

        # 快 / 慢两个积分窗口着色
        for x1, x2, color in [
            (q_start, q_fast_end, ROOT.kBlue),
            (q_fast_end, q_slow_end, ROOT.kRed),
        ]:
            if x2 > x1:
                box = ROOT.TBox(min(x1, x2), ymin, max(x1, x2), ymax)
                box.SetFillStyle(1001)
                box.SetFillColorAlpha(color, 0.15)
                box.SetLineWidth(0)
                box.Draw()
                keep.append(box)

        # 积分起点 + 两个积分终止位置
        for kk, color, label in [
            (q_start, ROOT.kRed, f"t_cfd={q_start:.1f} (Q start {CFD_FRAC*100:.0f}%)"),
            (q_fast_end, ROOT.kBlue, f"Q_fast end={q_fast_end:.1f} (t_cfd+{D_FAST})"),
            (q_slow_end, ROOT.kViolet + 2, f"Q_slow end={q_slow_end:.1f} (t_cfd+{D_SLOW})"),
        ]:
            if 0 <= kk < res["n"]:
                keep.extend(draw_vline(kk, ymin, ymax, color, label))

        # 过阈精化的二次多项式拟合曲线（t10 / t90 / t_cfd）
        for fit, color in [
            (res["t10_fit"], ROOT.kOrange + 2),
            (res["t90_fit"], ROOT.kMagenta + 2),
            (res["t_cfd_fit"], ROOT.kRed),
        ]:
            if fit is not None:
                flo, fhi, coeffs = fit
                gf = make_fit_graph(flo, fhi, coeffs)
                gf.SetLineColor(color)
                gf.SetLineWidth(2)
                gf.Draw("SAME L")
                keep.append(gf)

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