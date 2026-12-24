#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
psd_cfd.py — GAGG 脉冲波形 PSD：上升时间法 + CFD 门控积分法，标准 pyROOT 交互显示。

与 psd.py 结构一致，分析流程按约定做如下调整：
  1) 基线：前 N_BASELINE 个采样平均；
  2) 轻度平滑：对基线扣除后波形做 5 点中心移动平均（仅用于定时/找峰）；
  3) 峰定位：先取平滑波形 argmax 得整数峰位 k，再在 [k-PEAK_FIT_HALF, k+PEAK_FIT_HALF]
     上做自然三次样条，解析求亚采样峰值 t_peak / A_max；
  4) 上升时间：在峰前上升沿找 10% / 90% 幅度过阈点（线性插值），rise_time = (t90-t10)*2 ns；
  5) CFD 定时：阈值 T_cfd = f*A_max（f=0.2），峰前上升沿找过阈点 t_cfd（线性插值）；
  6) 浮点窗积分（用未平滑、基线扣除后波形）：
        Q_fast = [t_cfd, t_cfd+D_FAST]，Q_slow = [t_cfd+D_FAST, t_cfd+D_SLOW]；
  7) PID = 1 - Q_fast/(Q_fast+Q_slow) = Q_slow/(Q_fast+Q_slow)。

画布：
  c1（2×2）：左上=所有事件波形 TH2D，右上=所有事件平滑波形 TH2D，
            左下=上升时间 vs 能量，右下=PID vs 能量；
  c2（2×2）：左上=单个事件波形，右上=单个事件平滑波形，
            左下=上升时间 vs 能量（4 cut TGraph），右下=PID vs 能量（4 cut TGraph）；
  c3（2×1，新增）：左=PID vs 能量（4 cut TGraph），右=PID vs 上升时间（4 cut TGraph）。

交互：回车=下一个，p=上一个，q=退出，数字=跳到指定有效事件序号。

依赖：ROOT (pyROOT) + numpy；需要在带 X 显示的终端运行（如 WSL）。

运行示例：
  python3 psd_cfd.py \
      --base-dir /mnt/d/ubuntu_codes/jinr/data/PSD \
      --cut-dir  /mnt/d/ubuntu_codes/jinr/forge_jinr/Cut
"""


# ----------------最终版本-------------------

import os
import re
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
SAMPLE_NS = 2.0          # 采样间隔 (ns)
N_BASELINE = 300         # 基线：前 N 个采样平均
MA_W = 5                 # 移动平均窗宽（5 点中心平均，仅用于定时/找峰）

RISE_LOW_FRAC = 0.05    # 上升时间下限（峰值比例）
RISE_HIGH_FRAC = 0.60    # 上升时间上限（峰值比例）
CFD_FRAC = 0.90        # CFD 恒定比例（写死）0.05效果不错
PEAK_FIT_HALF = 200      # 三次样条拟合半宽（峰位 ± 该值）

D_FAST = 150              # 快积分窗宽（点 = 100 ns）
D_SLOW = 350             # 慢积分窗终点（点 = 500 ns）

MAX_SAMPLES = 5000       # 单条波形最大采样数
N_SAMPLE_WAVE = 500      # 总谱波形直方图最多填充的事件数

# 直方图 / 图轴范围
ENERGY_MAX = 30000.0     # 能量轴上限 (ADC)
RISE_MAX_NS = 500.0      # 上升时间轴上限 (ns)
PID_MIN = 0.0            # PID 轴下限
PID_MAX = 1.0            # PID 轴上限
WAVE_XMAX = 4000.0       # 波形 x 轴上限（采样序号）
WAVE_YMAX = 9000.0       # 波形 y 轴上限 (ADC)

CUT_NAMES = ["H_500_cut", "He_500_cut", "Li_500_cut"]

# CUT_NAMES = ["H_500_cut", "He_500_cut", "Li_500_cut", "Be_500_cut"]
# CUT_NAMES = ["H_cut", "He_cut", "Li_cut", "Be_cut"]
CUT_COLORS = [ROOT.kBlack, ROOT.kRed, ROOT.kBlue, ROOT.kGreen + 2]

D2_FILE = "out0341_0342_d2.root"
GAGG_FILE = "out0341_0342_gagg.root"

# D2_FILE = "out0318_0319_d2.root"
# GAGG_FILE = "out0318_0319_gagg.root"


# ---------------------------------------------------------------------------
# Cut 文件解析（解析 TCutG 宏并重建 ROOT.TCutG 对象）
# ---------------------------------------------------------------------------
def load_cut(name, path):
    """解析 ROOT 生成的 TCutG 宏文件，返回重建的 ROOT.TCutG 对象。"""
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
        cut.SetPoint(i, x, y)
    return cut


# ---------------------------------------------------------------------------
# 波形分析核心
# ---------------------------------------------------------------------------
def moving_average(x, w):
    """中心滑动平均（边缘复制填充，输出长度不变）。"""
    if w <= 1:
        return x
    kernel = np.ones(w) / w
    pad = w // 2
    xp = np.pad(x, pad, mode="edge")
    return np.convolve(xp, kernel, mode="valid")


def _thomas(lower, diag, upper, rhs):
    """求解三对角线性方程组（Thomas 算法）。"""
    n = len(rhs)
    c = np.zeros(n - 1)
    d = np.zeros(n)
    c[0] = upper[0] / diag[0]
    d[0] = rhs[0] / diag[0]
    for i in range(1, n):
        denom = diag[i] - lower[i - 1] * c[i - 1]
        d[i] = (rhs[i] - lower[i - 1] * d[i - 1]) / denom
        if i < n - 1:
            c[i] = upper[i] / denom
    x = np.zeros(n)
    x[n - 1] = d[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


def cubic_spline_peak(xs, ys):
    """
    对 (xs, ys) 做自然三次样条，解析求亚采样峰值。

    返回 (x_peak, y_peak)。节点数 < 3 时退化为 argmax。
    """
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    n = len(xs)
    if n < 3:
        i = int(np.argmax(ys))
        return float(xs[i]), float(ys[i])

    h = np.diff(xs)
    if np.any(h <= 0):
        i = int(np.argmax(ys))
        return float(xs[i]), float(ys[i])

    # 自然三次样条三对角系统（二阶导 m，端点 m=0）
    lower = np.zeros(n - 1)
    diag = np.zeros(n)
    upper = np.zeros(n - 1)
    rhs = np.zeros(n)
    diag[0] = 1.0
    upper[0] = 0.0
    rhs[0] = 0.0
    for i in range(1, n - 1):
        lower[i - 1] = h[i - 1]
        diag[i] = 2.0 * (h[i - 1] + h[i])
        upper[i] = h[i]
        rhs[i] = 6.0 * ((ys[i + 1] - ys[i]) / h[i] - (ys[i] - ys[i - 1]) / h[i - 1])
    diag[n - 1] = 1.0
    lower[n - 2] = 0.0
    rhs[n - 1] = 0.0

    m = _thomas(lower, diag, upper, rhs)

    # 各段系数：S_i(dx) = a + b*dx + c*dx^2 + d*dx^3，dx = x - xs[i]
    a = ys[:-1].copy()
    b = (ys[1:] - ys[:-1]) / h - h * (2.0 * m[:-1] + m[1:]) / 6.0
    c = m[:-1] / 2.0
    d = (m[1:] - m[:-1]) / (6.0 * h)

    # 全局极大：端点 + 各段解析极大（一阶导=0 且二阶导<0）
    best_x = float(xs[0])
    best_y = float(ys[0])
    if ys[-1] > best_y:
        best_x = float(xs[-1])
        best_y = float(ys[-1])

    for i in range(n - 1):
        bb = b[i]
        cc = c[i]
        dd = d[i]
        seg_h = h[i]
        cands = []
        if abs(dd) > 1e-14:
            disc = (2.0 * cc) ** 2 - 4.0 * 3.0 * dd * bb
            if disc >= 0.0:
                sq = math.sqrt(disc)
                for dx in ((-2.0 * cc + sq) / (6.0 * dd), (-2.0 * cc - sq) / (6.0 * dd)):
                    if 0.0 <= dx <= seg_h:
                        cands.append(dx)
        elif abs(cc) > 1e-14:
            dx = -bb / (2.0 * cc)
            if 0.0 <= dx <= seg_h:
                cands.append(dx)
        for dx in cands:
            if 2.0 * cc + 6.0 * dd * dx > 0.0:  # 仅保留极大值
                continue
            yv = a[i] + bb * dx + cc * dx * dx + dd * dx * dx * dx
            if yv > best_y:
                best_y = float(yv)
                best_x = float(xs[i] + dx)

    return best_x, best_y


def find_crossing(sm, target, i_from):
    """从 i_from 向下（向前）找上升沿上越过 target 的位置，线性插值。"""
    i = min(int(math.floor(i_from)), sm.size - 1)
    for j in range(i, 0, -1):
        if sm[j - 1] < target <= sm[j]:
            y0, y1 = sm[j - 1], sm[j]
            frac = (target - y0) / (y1 - y0) if y1 != y0 else 0.0
            return (j - 1) + frac
    if sm[0] >= target:
        return 0.0
    return None


def window_integral(w, t_start, t_end):
    """浮点窗积分（边界按小数线性加权），使用未平滑波形 w。"""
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
    单个事件的 PSD 分析（上升时间 + CFD 门控积分）。

    步骤：
      1. 基线：前 N_BASELINE 个采样平均；
      2. 先扣基线，再做 5 点移动平均（仅定时），取 argmax 得整数峰位 k；
      3. [k-PEAK_FIT_HALF, k+PEAK_FIT_HALF] 三次样条 → 亚采样峰 t_peak / A_max；
      4. 峰前 10%/90% 过阈（线性插值）→ rise_time = (t90-t10)*2 ns；
      5. CFD 过阈 t_cfd = f*A_max 在峰前的过阈点；
      6. 浮点窗积分（未平滑波形）：Q_fast=[t_cfd, t_cfd+D_FAST]，
         Q_slow=[t_cfd+D_FAST, t_cfd+D_SLOW]；
      7. PID = 1 - Q_fast/(Q_fast+Q_slow)。
    """
    x = np.asarray(samples, dtype=np.float64)
    n = x.size
    if n < MA_W + 2:
        return None

    nbase = min(N_BASELINE, n)
    baseline = float(x[:nbase].mean())
    sig = x - baseline
    sm = moving_average(sig, MA_W)

    k = int(np.argmax(sm))
    if k <= 0 or sm[k] <= 0.0:
        return None

    lo = max(0, k - PEAK_FIT_HALF)
    hi = min(n - 1, k + PEAK_FIT_HALF)
    xs_fit = np.arange(lo, hi + 1, dtype=np.float64)
    ys_fit = sm[lo:hi + 1]
    t_peak, peak_amp = cubic_spline_peak(xs_fit, ys_fit)
    if peak_amp <= 0.0:
        return None

    t10 = find_crossing(sm, RISE_LOW_FRAC * peak_amp, t_peak)
    t90 = find_crossing(sm, RISE_HIGH_FRAC * peak_amp, t_peak)
    if t10 is None or t90 is None or t90 <= t10:
        return None
    rise_ns = (t90 - t10) * SAMPLE_NS

    t_cfd = find_crossing(sm, CFD_FRAC * peak_amp, t_peak)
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
        "sm": sm,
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
    ap = argparse.ArgumentParser(description="GAGG 波形 PSD（上升时间 + CFD 门控积分）交互显示")
    ap.add_argument("--base-dir", default="/mnt/d/ubuntu_codes/jinr/data/PSD",
                    help="d2/gagg root 文件所在目录")
    ap.add_argument("--cut-dir", default="/mnt/d/ubuntu_codes/jinr/forge_jinr/Cut",
                    help="TCutG 宏文件所在目录")
    ap.add_argument("--max-events", type=int, default=None,
                    help="调试用：最多处理的事件数（不填=全部）")
    args = ap.parse_args()

    # ---- 加载 cut ----
    cuts = []
    for name in CUT_NAMES:
        p = os.path.join(args.cut_dir, name + ".C")
        if not os.path.exists(p):
            raise SystemExit(f"找不到 cut 文件: {p}")
        cuts.append(load_cut(name, p))
        print(f"加载 cut {name}: {cuts[-1].GetN()} 个顶点")

    # ---- 打开两棵树 ----
    d2_path = os.path.join(args.base_dir, D2_FILE)
    gagg_path = os.path.join(args.base_dir, GAGG_FILE)
    for p in (d2_path, gagg_path):
        if not os.path.exists(p):
            raise SystemExit(f"找不到数据文件: {p}")

    d2 = ROOT.TChain("tree")
    gagg = ROOT.TChain("tree")
    d2.Add(d2_path)
    gagg.Add(gagg_path)

    for b in ("num", "energy"):
        if not d2.GetBranch(b):
            raise SystemExit(f"d2 树缺少分支 '{b}'")
    for b in ("valid", "energy", "length", "samples"):
        if not gagg.GetBranch(b):
            raise SystemExit(f"gagg 树缺少分支 '{b}'")

    n_total = int(min(d2.GetEntries(), gagg.GetEntries()))
    if args.max_events is not None:
        n_total = min(n_total, args.max_events)
    print(f"总 entry 数: {n_total}")

    # ---- 直方图 ----
    hWaveAll = ROOT.TH2D("hWaveAll",
                         "All events waveform;Sample index;ADC",
                         1000, 0, WAVE_XMAX, 1000, 0, WAVE_YMAX)
    hWaveAll.SetDirectory(0)

    hSmoothAll = ROOT.TH2D("hSmoothAll",
                           "All events moving-average (baseline-subtracted);Sample index;ADC",
                           1000, 0, WAVE_XMAX, 1000, 0, WAVE_YMAX)
    hSmoothAll.SetDirectory(0)

    hRise = ROOT.TH2D("hRise",
                      "Rise time vs Energy;Energy (ADC);Rise time (ns)",
                      1000, 0, ENERGY_MAX, 500, 0, RISE_MAX_NS)
    hRise.SetDirectory(0)

    hPid = ROOT.TH2D("hPid",
                     "PID vs Energy;Energy (ADC);PID = 1 - Q_fast/(Q_fast+Q_slow)",
                     1000, 0, ENERGY_MAX, 1000, PID_MIN, PID_MAX)
    hPid.SetDirectory(0)

    # ---- 按 cut 分组的 TGraph 数据 ----
    cut_x = [[] for _ in CUT_NAMES]
    cut_rise = [[] for _ in CUT_NAMES]
    cut_pid = [[] for _ in CUT_NAMES]

    good_entries = []
    ana_list = []
    n_wave_filled = 0
    n_valid = 0

    report_every = 100000
    for i in range(n_total):
        d2.GetEntry(i)
        gagg.GetEntry(i)

        if d2.num != 1:
            continue
        if not gagg.valid:
            continue
        L = int(gagg.length)
        if L <= 0:
            continue

        samples = np.asarray(gagg.samples, dtype=np.float64)
        if L < samples.size:
            samples = samples[:L]

        res = analyze_event(samples)
        if res is None:
            continue

        g_en = float(gagg.energy)
        d2_e0 = float(d2.energy[0])

        cidx = -1
        for c in range(len(CUT_NAMES)):
            if cuts[c].IsInside(g_en, d2_e0):
                cidx = c
                break

        n_valid += 1
        good_entries.append(i)
        ana_list.append({
            "energy": g_en,
            "d2e0": d2_e0,
            "cutIdx": cidx,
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

        # 关联图（所有事件）
        hRise.Fill(g_en, res["rise_ns"])
        hPid.Fill(g_en, res["pid"])

        # 按 cut 分组
        if cidx >= 0:
            cut_x[cidx].append(g_en)
            cut_rise[cidx].append(res["rise_ns"])
            cut_pid[cidx].append(res["pid"])

        # 总谱波形直方图（最多填充 N_SAMPLE_WAVE 个事件）
        if n_wave_filled < N_SAMPLE_WAVE:
            for j in range(res["n"]):
                hWaveAll.Fill(j, samples[j])
                hSmoothAll.Fill(j, res["sm"][j])
            n_wave_filled += 1

        if (i + 1) % report_every == 0:
            print(f"  processed {i + 1}/{n_total}, valid={n_valid}", flush=True)

    print(f"\n有效分析事件数: {n_valid} (波形总谱填充 {n_wave_filled} 个)")
    if n_valid == 0:
        raise SystemExit("没有有效事件，请检查数据路径 / 参数。")

    # ---- 构建 4 个 cut 的 TGraph ----
    grRiseCut = []
    grPidCut = []
    grPidRiseCut = []
    for c in range(len(CUT_NAMES)):
        npts = len(cut_x[c])
        gr_r = ROOT.TGraph(npts)
        gr_r.SetName("grRise_" + CUT_NAMES[c])
        gr_p = ROOT.TGraph(npts)
        gr_p.SetName("grPid_" + CUT_NAMES[c])
        gr_pr = ROOT.TGraph(npts)
        gr_pr.SetName("grPidRise_" + CUT_NAMES[c])
        for j in range(npts):
            gr_r.SetPoint(j, cut_x[c][j], cut_rise[c][j])
            gr_p.SetPoint(j, cut_x[c][j], cut_pid[c][j])
            gr_pr.SetPoint(j, cut_rise[c][j], cut_pid[c][j])
        for gr in (gr_r, gr_p, gr_pr):
            gr.SetMarkerStyle(20)
            gr.SetMarkerSize(0.6)
            gr.SetMarkerColor(CUT_COLORS[c])
        grRiseCut.append(gr_r)
        grPidCut.append(gr_p)
        grPidRiseCut.append(gr_pr)

    # ---- 画布 ----
    c1 = ROOT.TCanvas("c1", "All events + correlations", 1200, 900)
    c1.Divide(2, 2)
    c2 = ROOT.TCanvas("c2", "Single event + cut graphs", 1200, 900)
    c2.Divide(2, 2)
    c3 = ROOT.TCanvas("c3", "PID vs energy / rise time (by cut)", 1200, 900)
    c3.Divide(2, 1)

    # 单个事件波形图
    gWave = ROOT.TGraph()
    gWave.SetName("gWave")
    gWave.SetLineColor(ROOT.kBlue)
    gWave.SetLineWidth(1)

    gSmooth = ROOT.TGraph()
    gSmooth.SetName("gSmooth")
    gSmooth.SetLineColor(ROOT.kRed)
    gSmooth.SetLineWidth(1)

    # 当前事件在关联图中的标记
    mRise1 = ROOT.TMarker(0, 0, 29)
    mRise1.SetMarkerColor(ROOT.kRed)
    mRise1.SetMarkerSize(2.0)
    mPid1 = ROOT.TMarker(0, 0, 29)
    mPid1.SetMarkerColor(ROOT.kRed)
    mPid1.SetMarkerSize(2.0)

    mRise2 = ROOT.TMarker(0, 0, 29)
    mRise2.SetMarkerColor(ROOT.kRed)
    mRise2.SetMarkerSize(2.0)
    mPid2 = ROOT.TMarker(0, 0, 29)
    mPid2.SetMarkerColor(ROOT.kRed)
    mPid2.SetMarkerSize(2.0)

    mPidE3 = ROOT.TMarker(0, 0, 29)
    mPidE3.SetMarkerColor(ROOT.kRed)
    mPidE3.SetMarkerSize(2.0)
    mPidR3 = ROOT.TMarker(0, 0, 29)
    mPidR3.SetMarkerColor(ROOT.kRed)
    mPidR3.SetMarkerSize(2.0)

    # 图例（只建一次）
    leg1 = ROOT.TLegend(0.7, 0.75, 0.9, 0.9)
    leg1.SetBorderSize(0)
    leg1.SetFillStyle(0)
    for c in range(len(CUT_NAMES)):
        leg1.AddEntry(grRiseCut[c], CUT_NAMES[c], "p")

    leg2 = ROOT.TLegend(0.7, 0.75, 0.9, 0.9)
    leg2.SetBorderSize(0)
    leg2.SetFillStyle(0)
    for c in range(len(CUT_NAMES)):
        leg2.AddEntry(grPidCut[c], CUT_NAMES[c], "p")

    leg3 = ROOT.TLegend(0.7, 0.75, 0.9, 0.9)
    leg3.SetBorderSize(0)
    leg3.SetFillStyle(0)
    for c in range(len(CUT_NAMES)):
        leg3.AddEntry(grPidCut[c], CUT_NAMES[c], "p")

    leg4 = ROOT.TLegend(0.7, 0.75, 0.9, 0.9)
    leg4.SetBorderSize(0)
    leg4.SetFillStyle(0)
    for c in range(len(CUT_NAMES)):
        leg4.AddEntry(grPidRiseCut[c], CUT_NAMES[c], "p")

    # ---- 交互扫描 ----
    cur = 0
    done = False
    keep = []

    while not done and 0 <= cur < len(good_entries):
        del keep[:]

        raw_entry = good_entries[cur]
        a = ana_list[cur]

        d2.GetEntry(raw_entry)
        gagg.GetEntry(raw_entry)
        L = int(gagg.length)
        samples = np.asarray(gagg.samples, dtype=np.float64)
        if L < samples.size:
            samples = samples[:L]
        res = analyze_event(samples)
        if res is None:  # 理论上不会发生
            cur += 1
            continue

        # ---- 构建单个事件波形图 ----
        gWave.Set(0)
        for j in range(res["n"]):
            gWave.SetPoint(gWave.GetN(), j, samples[j])
        gWave.SetTitle(
            f"GoodEvt {cur}/{len(good_entries) - 1} "
            f"(raw {raw_entry}, num={d2.num}, E_gagg={a['energy']:.0f}, "
            f"E_d2={a['d2e0']:.1f});Sample index;ADC")

        gSmooth.Set(0)
        for j in range(res["n"]):
            gSmooth.SetPoint(gSmooth.GetN(), j, res["sm"][j])
        gSmooth.SetTitle(
            f"Moving average (MA_W={MA_W}, baseline-subtracted);Sample index;ADC")

        # 当前事件在关联图中的坐标
        mRise1.SetX(a["energy"]); mRise1.SetY(a["rise_ns"])
        mPid1.SetX(a["energy"]); mPid1.SetY(a["pid"])
        mRise2.SetX(a["energy"]); mRise2.SetY(a["rise_ns"])
        mPid2.SetX(a["energy"]); mPid2.SetY(a["pid"])
        mPidE3.SetX(a["energy"]); mPidE3.SetY(a["pid"])
        mPidR3.SetX(a["rise_ns"]); mPidR3.SetY(a["pid"])

        # ================= c1 =================
        c1.cd(1)
        c1.GetPad(1).SetGrid()
        hWaveAll.Draw("COLZ")

        c1.cd(2)
        c1.GetPad(2).SetGrid()
        hSmoothAll.Draw("COLZ")

        c1.cd(3)
        c1.GetPad(3).SetGrid()
        hRise.Draw("COLZ")
        mRise1.Draw("SAME")

        c1.cd(4)
        c1.GetPad(4).SetGrid()
        hPid.Draw("COLZ")
        mPid1.Draw("SAME")
        c1.Update()

        # ================= c2 =================
        c2.cd(1)
        c2.GetPad(1).SetGrid()
        gWave.Draw("AL")
        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()
        for kk, color, label in [
            (res["t_cfd"], ROOT.kRed, f"t_cfd={res['t_cfd']:.1f}"),
            (res["t_cfd"] + D_FAST, ROOT.kBlue, f"t_cfd+{D_FAST}"),
            (res["t_cfd"] + D_SLOW, ROOT.kGreen + 2, f"t_cfd+{D_SLOW}"),
        ]:
            if 0 <= kk < res["n"]:
                keep.extend(draw_vline(kk, ymin, ymax, color, label))

        c2.cd(2)
        c2.GetPad(2).SetGrid()
        gSmooth.Draw("AL")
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

        c2.cd(3)
        c2.GetPad(3).SetGrid()
        first = True
        for c in range(len(CUT_NAMES)):
            gr = grRiseCut[c]
            if gr.GetN() > 0:
                if first:
                    gr.Draw("AP")
                    gr.SetTitle("Rise time vs Energy (by cut);Energy (ADC);Rise time (ns)")
                    gr.GetXaxis().SetLimits(0, ENERGY_MAX)
                    gr.SetMinimum(0)
                    gr.SetMaximum(RISE_MAX_NS)
                    first = False
                else:
                    gr.Draw("P SAME")
        leg1.Draw("SAME")
        mRise2.Draw("SAME")

        c2.cd(4)
        c2.GetPad(4).SetGrid()
        first = True
        for c in range(len(CUT_NAMES)):
            gr = grPidCut[c]
            if gr.GetN() > 0:
                if first:
                    gr.Draw("AP")
                    gr.SetTitle("PID vs Energy (by cut);Energy (ADC);PID = 1 - Q_fast/(Q_fast+Q_slow)")
                    gr.GetXaxis().SetLimits(0, ENERGY_MAX)
                    gr.SetMinimum(PID_MIN)
                    gr.SetMaximum(PID_MAX)
                    first = False
                else:
                    gr.Draw("P SAME")
        leg2.Draw("SAME")
        mPid2.Draw("SAME")
        c2.Update()

        # ================= c3（新增 2×1） =================
        c3.cd(1)
        c3.GetPad(1).SetGrid()
        first = True
        for c in range(len(CUT_NAMES)):
            gr = grPidCut[c]
            if gr.GetN() > 0:
                if first:
                    gr.Draw("AP")
                    gr.SetTitle("PID vs Energy (by cut);Energy (ADC);PID = 1 - Q_fast/(Q_fast+Q_slow)")
                    gr.GetXaxis().SetLimits(0, ENERGY_MAX)
                    gr.SetMinimum(PID_MIN)
                    gr.SetMaximum(PID_MAX)
                    first = False
                else:
                    gr.Draw("P SAME")
        leg3.Draw("SAME")
        mPidE3.Draw("SAME")

        c3.cd(2)
        c3.GetPad(2).SetGrid()
        first = True
        for c in range(len(CUT_NAMES)):
            gr = grPidRiseCut[c]
            if gr.GetN() > 0:
                if first:
                    gr.Draw("AP")
                    gr.SetTitle("PID vs Rise time (by cut);Rise time (ns);PID = 1 - Q_fast/(Q_fast+Q_slow)")
                    gr.GetXaxis().SetLimits(0, RISE_MAX_NS)
                    gr.SetMinimum(PID_MIN)
                    gr.SetMaximum(PID_MAX)
                    first = False
                else:
                    gr.Draw("P SAME")
        leg4.Draw("SAME")
        mPidR3.Draw("SAME")
        c3.Update()

        # ---- 交互：非阻塞读取命令 ----
        sys.stdout.write(
            f"\n[GoodEvt {cur}/{len(good_entries) - 1}] "
            f"回车=下一个, p=上一个, q=退出, 数字=跳到该有效事件序号: ")
        sys.stdout.flush()

        got = None
        while got is None:
            ROOT.gSystem.ProcessEvents()
            if c1.IsZombie() or c2.IsZombie() or c3.IsZombie():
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
                print("(already at first good event)")
        elif tok == "":
            cur += 1
        else:
            try:
                v = int(tok)
                if 0 <= v < len(good_entries):
                    cur = v
                else:
                    print(f"Invalid good-event index: {tok} "
                          f"(range 0..{len(good_entries) - 1})")
            except ValueError:
                print(f"Unknown command: {tok}")

    print("\nDone.")


if __name__ == "__main__":
    main()