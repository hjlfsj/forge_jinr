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
        waves[cidx].append(samples.tolist())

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

    print("已绘制完成。画布可交互：鼠标左键拖框 zoom，右键 unzoom。")
    print("按 q 或回车退出。")

    # 手动事件循环：持续处理 ROOT GUI 事件（保证 zoom/unzoom 可用），
    # 同时非阻塞监听键盘，按 q 或回车退出。
    while True:
        ROOT.gSystem.ProcessEvents()
        r, _, _ = select.select([sys.stdin], [], [], 0.1)
        if r:
            ch = sys.stdin.read(1)
            if ch in ("q", "\n", "\r"):
                break


if __name__ == "__main__":
    main()