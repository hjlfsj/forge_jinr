# -*- coding: utf-8 -*-
"""
read_wave.py — 读取 GAGG 波形，按粒子种类（H/He/Li/Be）分类并绘制。

功能：
  1) 可调参数：每种粒子最多展示的波形数 n，能量范围 [e1, e2]；
  2) 画布 c1（2×2）：4 个 TGraph，手动设置最大 x/y 轴范围，
     分别填充 n 个属于 H / He / Li / Be 的波形；
  3) 画布 c2（单图）：把 c1 中所有波形叠加到一张图上，
     不同粒子用不同颜色区分。

依赖：ROOT (pyROOT) + numpy；需要在带 X 显示的终端运行（如 WSL）。

运行示例：
  python3 read_wave.py \
      --base-dir /mnt/d/ubuntu_codes/jinr/data/PSD \
      --cut-dir  /mnt/d/ubuntu_codes/jinr/forge_jinr/Cut
"""

import os
import re
import sys
import math
import select
import argparse

import numpy as np
import ROOT

ROOT.gStyle.SetOptStat(0)

# ---------------------------------------------------------------------------
# 可调参数
# ---------------------------------------------------------------------------
N_MAX = 20        # 每种粒子最多展示的波形数 n
E1 = 4800         # 能量范围下限（ADC）
E2 = 5200.0      # 能量范围上限（ADC）
X_MAX = 4000      # 波形图 x 轴最大（采样序号）
Y_MIN = 0.0       # 波形图 y 轴最小（ADC）
Y_MAX = 9000.0    # 波形图 y 轴最大（ADC）

CUT_NAMES = ["H_500_cut", "He_500_cut", "Li_500_cut", "Be_500_cut"]
# CUT_NAMES = ["H_cut", "He_cut", "Li_cut", "Be_cut"]
CUT_COLORS = [ROOT.kBlack, ROOT.kRed, ROOT.kBlue, ROOT.kGreen + 2]

D2_FILE = "out0341_0341_d2.root"
GAGG_FILE = "out0341_0341_gagg.root"


# D2_FILE = "out0318_0319_d2.root"
# GAGG_FILE = "out0318_0319_gagg.root"


# ---------------------------------------------------------------------------
# 峰值拟合参数（直接在基线扣除后的原波形上找峰，无移动平均）
# ---------------------------------------------------------------------------
N_BASELINE = 300        # 基线：前 N 个采样平均
RISE_LOW_FRAC = 0.10    # 上升时间下限（峰值比例）
RISE_HIGH_FRAC = 0.60   # 上升时间上限（峰值比例）
CFD_FRAC = 0.90         # CFD 恒定比例
PEAK_FIT_HALF = 100     # 二次多项式拟合半宽（峰位 ± 该值）
CROSS_FIT_HALF = 10     # 过阈精化：插值结果前后各取 10 点做二次多项式拟合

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
# 波形 TGraph 构造（逐点 SetPoint，避免 numpy 数组直接传参）
# ---------------------------------------------------------------------------
def make_wave_graph(samples, color):
    """把一列采样值变成折线 TGraph（x = 采样序号，y = ADC）。"""
    g = ROOT.TGraph(len(samples))
    g.SetLineColor(color)
    g.SetLineWidth(1)
    for i, v in enumerate(samples):
        g.SetPoint(i, i, v)
    return g


def draw_empty_frame(title, xmax, ymin, ymax):
    """画一个空框架（无波形时占位，仅显示坐标轴）。"""
    frm = ROOT.TGraph(1)
    frm.SetPoint(0, 0, 0)
    frm.SetMarkerSize(0)
    frm.Draw("AP")
    frm.SetTitle(title)
    frm.GetXaxis().SetLimits(0, xmax)
    frm.SetMinimum(ymin)
    frm.SetMaximum(ymax)
    return frm


# ---------------------------------------------------------------------------
# 峰值拟合核心（二次多项式最小二乘拟合）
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


def quad_poly_curve(xs, ys, npts=400):
    """在 [xs[0], xs[-1]] 上细分辨率求二次多项式拟合曲线（仅用于绘制拟合线）。"""
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    n = len(xs)
    if n < 3:
        return xs.copy(), ys.copy()
    coeff = np.polyfit(xs, ys, 2)
    xs_eval = np.linspace(xs[0], xs[-1], npts)
    ys_eval = np.polyval(coeff, xs_eval)
    return xs_eval, ys_eval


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

    返回 (x_refined, fit_x, fit_y)；fit_x/fit_y 为拟合多项式在窗口内的采样点
    （用于绘制），无法拟合时为 (x_refined, None, None)。
    """
    if x_approx is None:
        return None, None, None
    n = sig.size
    i0 = int(math.floor(x_approx))
    lo = max(0, i0 - CROSS_FIT_HALF)
    hi = min(n - 1, i0 + CROSS_FIT_HALF)
    if hi - lo + 1 < 3:
        return x_approx, None, None

    xs = np.arange(lo, hi + 1, dtype=np.float64)
    ys = sig[lo:hi + 1]
    coeff = np.polyfit(xs, ys, 2)
    a2, a1, a0 = coeff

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
    x_refined = best if best is not None else x_approx

    fit_x = np.linspace(lo, hi, 200)
    fit_y = np.polyval(coeff, fit_x)
    return x_refined, fit_x, fit_y


def analyze_peak(samples):
    """
    单个事件的峰值拟合（直接在基线扣除后的原波形上找峰，不做移动平均）：

      1. 基线：前 N_BASELINE 个采样平均；
      2. 扣基线得到原波形 sig，argmax 得整数峰位 k；
      3. [k-PEAK_FIT_HALF, k+PEAK_FIT_HALF] 二次多项式拟合 → 亚采样峰 t_peak / peak_amp；
      4. 峰前 RISE_LOW/RISE_HIGH/CFD 比例过阈（线性插值定位 + 前后 10 点二次多项式拟合精化）→ t10/t90/t_cfd。

    同时返回二次多项式拟合曲线采样点（fit_x, fit_y）用于绘制。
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

    t10, fit10_x, fit10_y = refine_crossing(
        sig, RISE_LOW_FRAC * peak_amp,
        find_crossing(sig, RISE_LOW_FRAC * peak_amp, t_peak))
    t90, fit90_x, fit90_y = refine_crossing(
        sig, RISE_HIGH_FRAC * peak_amp,
        find_crossing(sig, RISE_HIGH_FRAC * peak_amp, t_peak))
    t_cfd, fitcfd_x, fitcfd_y = refine_crossing(
        sig, CFD_FRAC * peak_amp,
        find_crossing(sig, CFD_FRAC * peak_amp, t_peak))

    fit_x, fit_y = quad_poly_curve(xs_fit, ys_fit)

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
        "fit_x": fit_x,
        "fit_y": fit_y,
        "fit10_x": fit10_x,
        "fit10_y": fit10_y,
        "fit90_x": fit90_x,
        "fit90_y": fit90_y,
        "fitcfd_x": fitcfd_x,
        "fitcfd_y": fitcfd_y,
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
    ap = argparse.ArgumentParser(description="读取并分类绘制 GAGG 波形")
    ap.add_argument("--base-dir", default="/mnt/d/ubuntu_codes/jinr/data/PSD",
                    help="d2/gagg root 文件所在目录")
    ap.add_argument("--cut-dir", default="/mnt/d/ubuntu_codes/jinr/forge_jinr/Cut",
                    help="TCutG 宏文件所在目录")
    ap.add_argument("--n", type=int, default=N_MAX,
                    help=f"每种粒子最多展示的波形数（默认 {N_MAX}）")
    ap.add_argument("--e1", type=float, default=E1,
                    help=f"能量范围下限（默认 {E1}）")
    ap.add_argument("--e2", type=float, default=E2,
                    help=f"能量范围上限（默认 {E2}）")
    ap.add_argument("--xmax", type=float, default=X_MAX,
                    help=f"波形图 x 轴最大（默认 {X_MAX}）")
    ap.add_argument("--ymax", type=float, default=Y_MAX,
                    help=f"波形图 y 轴最大（默认 {Y_MAX}）")
    args = ap.parse_args()

    if args.e1 >= args.e2:
        raise SystemExit("e1 必须小于 e2")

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
    print(f"总 entry 数: {n_total}")

    # ---- 按粒子种类收集波形 ----
    waves = [[] for _ in CUT_NAMES]   # 每个元素：该粒子的波形列表
    n_inside = [0] * len(CUT_NAMES)
    scan_waves = []                   # 用于 c3 逐事件扫描：{cidx, entry, g_en, d2_e0, samples}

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

        g_en = float(gagg.energy)
        d2_e0 = float(d2.energy[0])

        # 能量范围筛选（以 gagg 能量为参照，与 PSD 关联图 x 轴一致）
        if not (args.e1 <= g_en <= args.e2):
            continue

        cidx = -1
        for c in range(len(CUT_NAMES)):
            if cuts[c].IsInside(g_en, d2_e0):
                cidx = c
                break
        if cidx < 0:
            continue

        n_inside[cidx] += 1
        if len(waves[cidx]) >= args.n:
            continue

        samples = np.asarray(gagg.samples, dtype=np.float64)
        if L < samples.size:
            samples = samples[:L]
        samples_list = samples.tolist()
        waves[cidx].append(samples_list)
        scan_waves.append({
            "cidx": cidx,
            "entry": i,
            "g_en": g_en,
            "d2_e0": d2_e0,
            "samples": samples_list,
        })

    print(f"能量范围 [{args.e1}, {args.e2}] 内各粒子事件数: "
          + ", ".join(f"{CUT_NAMES[c]}={n_inside[c]}" for c in range(len(CUT_NAMES))))

    keep = []  # 保持对象引用，防止被垃圾回收

    # ================= c1：2×2，每种粒子一个 pad =================
    c1 = ROOT.TCanvas("c1", "Waveforms by particle", 1200, 900)
    c1.Divide(2, 2)
    for c in range(len(CUT_NAMES)):
        pad = c1.cd(c + 1)
        pad.SetGrid()
        first = True
        for samples in waves[c]:
            g = make_wave_graph(samples, CUT_COLORS[c])
            keep.append(g)
            if first:
                g.Draw("AL")
                g.SetTitle(
                    f"{CUT_NAMES[c]} waveforms ({len(waves[c])} shown);Sample index;ADC")
                g.GetXaxis().SetLimits(0, args.xmax)
                g.SetMinimum(Y_MIN)
                g.SetMaximum(args.ymax)
                first = False
            else:
                g.Draw("L SAME")
        if first:  # 该粒子在能量范围内没有波形，画空框架占位
            keep.append(draw_empty_frame(
                f"{CUT_NAMES[c]} waveforms (0 shown);Sample index;ADC",
                args.xmax, Y_MIN, args.ymax))
    c1.Update()

    # ================= c2：单图叠加所有波形，按粒子颜色区分 =================
    c2 = ROOT.TCanvas("c2", "All waveforms", 1200, 900)
    c2.SetGrid()
    first = True
    first_gr = [None] * len(CUT_NAMES)
    for c in range(len(CUT_NAMES)):
        for samples in waves[c]:
            g = make_wave_graph(samples, CUT_COLORS[c])
            keep.append(g)
            if first:
                g.Draw("AL")
                g.SetTitle("All waveforms;Sample index;ADC")
                g.GetXaxis().SetLimits(0, args.xmax)
                g.SetMinimum(Y_MIN)
                g.SetMaximum(args.ymax)
                first = False
            else:
                g.Draw("L SAME")
            if first_gr[c] is None:
                first_gr[c] = g

    if first:  # 完全没有波形，画空框架占位
        keep.append(draw_empty_frame(
            "All waveforms;Sample index;ADC", args.xmax, Y_MIN, args.ymax))

    # 图例：只列出实际有波形的粒子
    leg = ROOT.TLegend(0.75, 0.7, 0.9, 0.9)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    for c in range(len(CUT_NAMES)):
        if first_gr[c] is not None:
            leg.AddEntry(first_gr[c], CUT_NAMES[c], "l")
    leg.Draw()
    keep.append(leg)

    c2.Update()

    print("已绘制 c1/c2。")
    print("c3 将逐事件扫描 cut 内波形：回车=下一个, p=上一个, q=退出, "
          "数字=跳到指定事件序号。")

    # ================= c3：逐事件扫描 cut 中波形 + 峰值拟合 =================
    c3 = ROOT.TCanvas("c3", "Peak fit scan (cut waveforms)", 1200, 900)
    c3.Divide(2, 1)

    gRaw3 = ROOT.TGraph()
    gRaw3.SetName("gRaw3")
    gSig3 = ROOT.TGraph()
    gSig3.SetName("gSig3")
    gFit3 = ROOT.TGraph()
    gFit3.SetName("gFit3")
    gCross10 = ROOT.TGraph()
    gCross10.SetName("gCross10")
    gCross90 = ROOT.TGraph()
    gCross90.SetName("gCross90")
    gCrossCFD = ROOT.TGraph()
    gCrossCFD.SetName("gCrossCFD")

    keep3 = []   # 仅保存当前事件的竖直标注线，避免污染 c1/c2 的 keep 列表

    cur = 0
    n_scan = len(scan_waves)
    if n_scan == 0:
        print("没有可扫描的 cut 内波形。")
    done = False
    while not done and 0 <= cur < n_scan:
        del keep3[:]

        item = scan_waves[cur]
        samples = np.asarray(item["samples"], dtype=np.float64)
        res = analyze_peak(samples)
        if res is None:  # 理论上不会发生
            cur += 1
            continue

        color = CUT_COLORS[item["cidx"]]

        # ---- 原始波形（按粒子种类着色）----
        gRaw3.Set(0)
        gRaw3.SetLineColor(color)
        gRaw3.SetLineWidth(1)
        for j in range(res["n"]):
            gRaw3.SetPoint(gRaw3.GetN(), j, samples[j])
        gRaw3.SetTitle(
            f"[{cur}/{n_scan - 1}] {CUT_NAMES[item['cidx']]} "
            f"(entry {item['entry']}, E_gagg={item['g_en']:.0f}, "
            f"E_d2={item['d2_e0']:.1f});Sample index;ADC")

        # ---- 基线扣除后的原波形（无移动平均）----
        gSig3.Set(0)
        gSig3.SetLineColor(color)
        gSig3.SetLineWidth(1)
        for j in range(res["n"]):
            gSig3.SetPoint(gSig3.GetN(), j, res["sig"][j])
        gSig3.SetTitle(
            "Baseline-subtracted waveform (no moving average);Sample index;ADC")

        # ---- 二次多项式拟合曲线（峰位）----
        gFit3.Set(0)
        gFit3.SetLineColor(ROOT.kRed)
        gFit3.SetLineWidth(2)
        for xx, yy in zip(res["fit_x"], res["fit_y"]):
            gFit3.SetPoint(gFit3.GetN(), float(xx), float(yy))

        # ---- 三个过阈点附近的二次多项式拟合曲线 ----
        for gr, xxk, yyk, cc in [
            (gCross10, "fit10_x", "fit10_y", ROOT.kOrange + 2),
            (gCross90, "fit90_x", "fit90_y", ROOT.kMagenta + 2),
            (gCrossCFD, "fitcfd_x", "fitcfd_y", ROOT.kRed),
        ]:
            gr.Set(0)
            gr.SetLineColor(cc)
            gr.SetLineWidth(2)
            if res[xxk] is not None:
                for xx, yy in zip(res[xxk], res[yyk]):
                    gr.SetPoint(gr.GetN(), float(xx), float(yy))

        # ---- pad 1：原始波形 + 峰位标记 ----
        c3.cd(1)
        c3.GetPad(1).SetGrid()
        gRaw3.Draw("AL")
        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()
        if 0 <= res["t_peak"] < res["n"]:
            keep3.extend(draw_vline(res["t_peak"], ymin, ymax, ROOT.kGreen + 2,
                                    f"t_peak={res['t_peak']:.1f}"))

        # ---- pad 2：基线扣除波形 + 多项式拟合 + 过阈点标记 ----
        c3.cd(2)
        c3.GetPad(2).SetGrid()
        gSig3.Draw("AL")
        gFit3.Draw("L SAME")
        for gr in (gCross10, gCross90, gCrossCFD):
            if gr.GetN() > 0:
                gr.Draw("L SAME")
        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()
        for kk, cc, lbl in [
            (res["t10"], ROOT.kOrange + 2,
             f"t10={res['t10']:.1f} ({RISE_LOW_FRAC * 100:.0f}%)"),
            (res["t90"], ROOT.kMagenta + 2,
             f"t90={res['t90']:.1f} ({RISE_HIGH_FRAC * 100:.0f}%)"),
            (res["t_cfd"], ROOT.kRed,
             f"t_cfd={res['t_cfd']:.1f} ({CFD_FRAC * 100:.0f}%)"),
        ]:
            if kk is not None and 0 <= kk < res["n"]:
                keep3.extend(draw_vline(kk, ymin, ymax, cc, lbl))

        # 非整数峰位：二次多项式拟合求得的亚采样峰值点（t_peak, peak_amp）
        if 0 <= res["t_peak"] < res["n"]:
            keep3.extend(draw_vline(
                res["t_peak"], ymin, ymax, ROOT.kGreen + 2,
                f"poly peak: t={res['t_peak']:.2f}, A={res['peak_amp']:.1f}"))
            mk = ROOT.TMarker(res["t_peak"], res["peak_amp"], 20)
            mk.SetMarkerColor(ROOT.kGreen + 2)
            mk.SetMarkerSize(1.6)
            mk.Draw("SAME")
            keep3.append(mk)
        c3.Update()

        # ---- 终端交互：非阻塞读取命令 ----
        sys.stdout.write(
            f"[Event {cur}/{n_scan - 1}] {CUT_NAMES[item['cidx']]}  "
            f"回车=下一个, p=上一个, q=退出, 数字=跳转: ")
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
                print("(already at first event)")
        elif tok == "":
            cur += 1
        else:
            try:
                v = int(tok)
                if 0 <= v < n_scan:
                    cur = v
                else:
                    print(f"Invalid event index: {tok} (range 0..{n_scan - 1})")
            except ValueError:
                print(f"Unknown command: {tok}")

    print("\nDone.")


if __name__ == "__main__":
    main()