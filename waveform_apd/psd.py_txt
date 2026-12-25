#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
psd.py — GAGG 脉冲波形脉冲形状甄别 (PSD)，标准 pyROOT 交互显示。

对齐 view_waveforms.C 的交互与分析逻辑，按约定做如下调整：
  1) 峰值定位：先扣基线，再做 av=2 的五点移动平均，取 argmax 作为峰值位置 k；
  2) 上升时间：在移动平均波形上从 k 向前找 RISE_LOW_FRAC / RISE_HIGH_FRAC 峰值位置 k1 / k2（线性插值），
     rise_time = (k2 - k1) * 2 ns；
  3) 积分：Q1 = (k-(k2-k1))→(k+Q1_GATE) 积分，Q2 = k→波形末尾 积分；
  4) 只使用标准 ROOT 绘制画布，不保存图片，交互式逐个扫描。

画布（均为 2×2）：
  c1：左上 = 所有事件波形 TH2D(400,0,4000,400,0,1000)
      右上 = 所有事件移动平均波形 TH2D
      左下 = 上升时间 vs 能量
      右下 = 1 - Q1/Q2 vs 能量
  c2：左上 = 单个当前事件波形
      右上 = 单个当前事件移动平均波形
      左下 = 上升时间 vs 能量（仅 4 个 cut 的 TGraph，不同颜色）
      右下 = 1 - Q1/Q2 vs 能量（仅 4 个 cut 的 TGraph，不同颜色）

交互：回车=下一个，p=上一个，q=退出，数字=跳到指定有效事件序号。

依赖：ROOT (pyROOT) + numpy；需要在带 X 显示的终端运行（如 WSL）。

运行示例（WSL 路径与 view_waveforms.C 一致）：
  python3 psd.py \
      --base-dir /mnt/d/ubuntu_codes/jinr/data/PSD \
      --cut-dir  /mnt/d/ubuntu_codes/jinr/forge_jinr/Cut
"""

import os
import re
import sys
import argparse
import select

import numpy as np

import ROOT

# 交互模式：不要 SetBatch(True)
ROOT.gStyle.SetOptStat(0)

# ---------------------------------------------------------------------------
# 采集 / 分析参数（均已确认）
# ---------------------------------------------------------------------------
SAMPLE_NS = 2.0     # 采样间隔 (ns)
N_BASELINE = 100     # 基线：前 N 个采样平均
AV =    2*5      # 移动平均半宽，五点中心平均
WINDOW = 2 * AV + 1
RISE_LOW_FRAC = 0.05   # 上升时间下限（峰值比例）
RISE_HIGH_FRAC = 0.60  # 上升时间上限（峰值比例）
Q1_GATE = 100        # 短门宽度（采样）
Q2_GATE = 1500
MAX_SAMPLES = 5000
N_SAMPLE_WAVE = 500  # 总谱波形直方图最多填充的事件数

CUT_NAMES = ["H_500_cut", "He_500_cut", "Li_500_cut", "Be_500_cut"]
# CUT_NAMES = ["H_cut", "He_cut", "Li_cut", "Be_cut"]
CUT_COLORS = [ROOT.kBlack, ROOT.kRed, ROOT.kBlue, ROOT.kGreen + 2]

D2_FILE = "out0323_0324_d2.root"
GAGG_FILE = "out0323_0324_gagg.root"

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


def rising_cross(sm, target, i_peak):
    """从峰值向下（向前）找上升沿上越过 target 的位置，线性插值。"""
    for i in range(i_peak, 0, -1):
        if sm[i - 1] < target <= sm[i]:
            y0, y1 = sm[i - 1], sm[i]
            frac = (target - y0) / (y1 - y0) if y1 != y0 else 0.0
            return (i - 1) + frac
    if sm[0] >= target:
        return 0.0
    return None


def analyze_event(samples):
    """
    单个事件的 PSD 分析。

    步骤：
      1. 基线：前 N_BASELINE 个采样平均；
      2. 先扣基线，再做五点移动平均，取 argmax 作为峰值位置 k；
      3. 从 k 向前找 RISE_LOW_FRAC / RISE_HIGH_FRAC 峰值位置 k1 / k2（线性插值），rise = (k2-k1)*2 ns；
      4. Q1 = (k-(k2-k1))→(k+Q1_GATE) 积分，Q2 = k→波形末尾 积分。
    """
    x = np.asarray(samples, dtype=np.float64)
    n = x.size
    if n < 2 * WINDOW + 1:
        return None

    nbase = min(N_BASELINE, n)
    baseline = float(x[:nbase].mean())
    sig = x - baseline
    sm = moving_average(sig, WINDOW)

    k = int(np.argmax(sm))
    peak_amp = float(sm[k])
    if peak_amp <= 0.0:
        return None

    k1 = rising_cross(sm, RISE_LOW_FRAC * peak_amp, k)    # 上升沿下限（较早）
    k2 = rising_cross(sm, RISE_HIGH_FRAC * peak_amp, k)   # 上升沿上限（较晚）
    if k1 is None or k2 is None or k2 <= k1:
        return None

    rise_ns = (k2 - k1) * SAMPLE_NS

    i_q1 = int(round(k - (k2 - k1)))
    q1 = float(sig[i_q1:k + Q1_GATE].sum())
    q2 = float(sig[i_q1:k+Q2_GATE].sum())
    if q2 == 0.0:
        return None
    ratio = 1.0 - q1 / q2

    return {
        "n": n,
        "baseline": baseline,
        "sm": sm,
        "k": k,
        "peak_amp": peak_amp,
        "k1": k1,
        "k2": k2,
        "rise_ns": rise_ns,
        "q1": q1,
        "q2": q2,
        "ratio": ratio,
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
    ap = argparse.ArgumentParser(description="GAGG 波形 PSD 交互显示")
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

    # ---- 打开两棵树（等价于 view_waveforms.C 的 TChain + friend） ----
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
                         1000, 0, 4000, 1000, 0, 9000)
    hWaveAll.SetDirectory(0)

    hSmoothAll = ROOT.TH2D("hSmoothAll",
                           "All events moving-average (baseline-subtracted);Sample index;ADC",
                           1000, 0, 4000, 1000, 0, 9000)
    hSmoothAll.SetDirectory(0)

    hRise = ROOT.TH2D("hRise",
                      "Rise time vs Energy;Energy (ADC);Rise time (ns)",
                      1000, 0, 30000, 500, 0, 500)
    hRise.SetDirectory(0)

    hRatio = ROOT.TH2D("hRatio",
                       "1 - Q1/Q2 vs Energy;Energy (ADC);1 - Q1/Q2",
                       1000, 0, 30000, 1000, 0.75, 1.05)
    hRatio.SetDirectory(0)

    # ---- 按 cut 分组的 TGraph 数据 ----
    cut_x = [[] for _ in CUT_NAMES]
    cut_rise = [[] for _ in CUT_NAMES]
    cut_ratio = [[] for _ in CUT_NAMES]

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
            "peak_amp": res["peak_amp"],
            "k1": res["k1"],
            "k2": res["k2"],
            "rise_ns": res["rise_ns"],
            "ratio": res["ratio"],
        })

        # 关联图（所有事件）
        hRise.Fill(g_en, res["rise_ns"])
        hRatio.Fill(g_en, res["ratio"])

        # 按 cut 分组
        if cidx >= 0:
            cut_x[cidx].append(g_en)
            cut_rise[cidx].append(res["rise_ns"])
            cut_ratio[cidx].append(res["ratio"])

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
    grRatioCut = []
    for c in range(len(CUT_NAMES)):
        npts = len(cut_x[c])
        gr_r = ROOT.TGraph(npts)
        gr_r.SetName("grRise_" + CUT_NAMES[c])
        gr_q = ROOT.TGraph(npts)
        gr_q.SetName("grRatio_" + CUT_NAMES[c])
        for j in range(npts):
            gr_r.SetPoint(j, cut_x[c][j], cut_rise[c][j])
            gr_q.SetPoint(j, cut_x[c][j], cut_ratio[c][j])
        for gr in (gr_r, gr_q):
            gr.SetMarkerStyle(20)
            gr.SetMarkerSize(0.6)
            gr.SetMarkerColor(CUT_COLORS[c])
        grRiseCut.append(gr_r)
        grRatioCut.append(gr_q)

    # ---- 画布 ----
    c1 = ROOT.TCanvas("c1", "All events + correlations", 1200, 900)
    c1.Divide(2, 2)
    c2 = ROOT.TCanvas("c2", "Single event + cut graphs", 1200, 900)
    c2.Divide(2, 2)

    # 单个事件波形图
    gWave = ROOT.TGraph()
    gWave.SetName("gWave")
    gWave.SetLineColor(ROOT.kBlue)
    gWave.SetLineWidth(1)

    gSmooth = ROOT.TGraph()
    gSmooth.SetName("gSmooth")
    gSmooth.SetLineColor(ROOT.kRed)
    gSmooth.SetLineWidth(1)

    # 当前事件在关联图中的标记（c1、c2 都标）
    mRise1 = ROOT.TMarker(0, 0, 29)
    mRise1.SetMarkerColor(ROOT.kRed)
    mRise1.SetMarkerSize(2.0)
    mRatio1 = ROOT.TMarker(0, 0, 29)
    mRatio1.SetMarkerColor(ROOT.kRed)
    mRatio1.SetMarkerSize(2.0)
    mRise2 = ROOT.TMarker(0, 0, 29)
    mRise2.SetMarkerColor(ROOT.kRed)
    mRise2.SetMarkerSize(2.0)
    mRatio2 = ROOT.TMarker(0, 0, 29)
    mRatio2.SetMarkerColor(ROOT.kRed)
    mRatio2.SetMarkerSize(2.0)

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
        leg2.AddEntry(grRatioCut[c], CUT_NAMES[c], "p")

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
            f"Moving average (av={AV}, baseline-subtracted), k={res['k']};"
            f"Sample index;ADC")

        # 当前事件在关联图中的坐标
        mRise1.SetX(a["energy"]); mRise1.SetY(a["rise_ns"])
        mRatio1.SetX(a["energy"]); mRatio1.SetY(a["ratio"])
        mRise2.SetX(a["energy"]); mRise2.SetY(a["rise_ns"])
        mRatio2.SetX(a["energy"]); mRatio2.SetY(a["ratio"])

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
        hRatio.Draw("COLZ")
        mRatio1.Draw("SAME")
        c1.Update()

        # ================= c2 =================
        c2.cd(1)
        c2.GetPad(1).SetGrid()
        gWave.Draw("AL")
        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()
        q1_start = int(round(res["k"] - (res["k2"] - res["k1"])))
        for kk, color, label in [
            (q1_start, ROOT.kRed, f"k-(k2-k1)={q1_start}"),
            (res["k"], ROOT.kGreen + 2, f"k={res['k']}"),
            (res["k"] + Q1_GATE, ROOT.kBlue, f"k+{Q1_GATE}"),
        ]:
            if 0 <= kk < res["n"]:
                keep.extend(draw_vline(kk, ymin, ymax, color, label))

        c2.cd(2)
        c2.GetPad(2).SetGrid()
        gSmooth.Draw("AL")
        ymin = ROOT.gPad.GetUymin()
        ymax = ROOT.gPad.GetUymax()
        for kk, color, label in [
            (res["k1"], ROOT.kOrange + 2, f"k1={res['k1']:.1f} ({RISE_LOW_FRAC*100:.0f}%)"),
            (res["k2"], ROOT.kMagenta + 2, f"k2={res['k2']:.1f} ({RISE_HIGH_FRAC*100:.0f}%)"),
            (res["k"], ROOT.kRed, f"k={res['k']}"),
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
                    gr.GetXaxis().SetLimits(0, 30000)
                    gr.SetMinimum(0)
                    gr.SetMaximum(1000)
                    first = False
                else:
                    gr.Draw("P SAME")
        leg1.Draw("SAME")
        mRise2.Draw("SAME")

        c2.cd(4)
        c2.GetPad(4).SetGrid()
        first = True
        for c in range(len(CUT_NAMES)):
            gr = grRatioCut[c]
            if gr.GetN() > 0:
                if first:
                    gr.Draw("AP")
                    gr.SetTitle("1 - Q1/Q2 vs Energy (by cut);Energy (ADC);1 - Q1/Q2")
                    gr.GetXaxis().SetLimits(0, 30000)
                    gr.SetMinimum(0.45)
                    gr.SetMaximum(1.05)
                    first = False
                else:
                    gr.Draw("P SAME")
        leg2.Draw("SAME")
        mRatio2.Draw("SAME")
        c2.Update()

        # ---- 交互：非阻塞读取命令 ----
        sys.stdout.write(
            f"\n[GoodEvt {cur}/{len(good_entries) - 1}] "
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