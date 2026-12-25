
// view_waveforms.C
// 用法：
//   root -l 'view_waveforms.C("/home/jinrdaq/root_data/exp", 158, 173)'
//
// 交互：
//   回车    -> 下一个有效事件
//   p       -> 上一个有效事件
//   q       -> 退出
//   数字 n  -> 跳到该有效事件序号 n（有效事件列表的序号，不是原始 entry）
//   画布支持 zoom / unzoom / 拖动（ROOT 标准 GUI 操作）
//
// 算法（Pixie-16 数字 CFD）：
//   1) 基线：前 N_BASELINE 个采样平均；
//   2) 基线扣除后计算快滤波 FF 与 CFD 曲线；
//   3) FF[i] = Σsig[i-FL+1..i] - Σsig[i-(2FL+FG-1)..i-(FL+FG)]（前缀和 O(N)）；
//   4) CFD[i+D] = FF[i+D]·(1-w/8) - FF[i]；
//   5) 找正峰 i_pos、负谷 i_neg，要求 i_pos < i_neg；
//   6) k1：从 i_pos 向左找 CFD 上穿 +T_pos；
//      k2：i_pos 到 i_neg 之间找 CFD 正到负过零；
//      k3：从 i_pos 向右找 CFD 下穿 -T_neg；
//   7) 上升时间 rise = (k3 - k1)·SAMPLE_NS；
//   8) 门积分从 k2 开始：Q_fast=[k2, k2+D_FAST]，Q_slow=[k2+D_FAST, k2+D_SLOW]；
//   9) PID = 1 - Q_fast/(Q_fast+Q_slow)。

#include <iostream>
#include <string>
#include <vector>
#include <cctype>
#include <cmath>
#include <algorithm>

#include <sys/select.h>
#include <unistd.h>

#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TGraph.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TString.h"
#include "TStyle.h"
#include "TLine.h"
#include "TMarker.h"
#include "TText.h"
#include "TLegend.h"
#include "TCutG.h"
#include "TROOT.h"
#include "TSystem.h"

constexpr int    kMaxSamples = 5000;
constexpr int    N_BASELINE  = 300;    // 基线点数（600 ns）
constexpr int    MA_W        = 5;      // 最小有效采样长度保护
constexpr double SAMPLE_NS   = 2.0;    // 采样间隔 (ns)

// ---- Pixie-16 数字 CFD 参数（500 MHz，2 ns/点）----
constexpr int    FL        = 32;       // 快滤波长度（点）
constexpr int    FG        = 32;       // 快间隙（点）
constexpr int    CFD_D     = 24;       // CFD 延迟（点）
constexpr int    CFD_W     = 0;        // CFD 缩放因子（0~7），scale = 1 - CFD_W/8
constexpr double CFD_THR   = 1000.0;    // 固定阈值（正负方向）

// ---- 门积分 ----
constexpr int    D_FAST    = 150;      // 快积分窗宽（点，300 ns）
constexpr int    D_SLOW    = 350;      // 慢积分窗终点（点，700 ns）

constexpr int    kMaxMul   = 32;

// ---- 4 个 cut 配置 ----
const char* kCutMacros[4] = {
    "/mnt/d/ubuntu_codes/jinr/forge_jinr/Cut/H_500_cut.C",
    "/mnt/d/ubuntu_codes/jinr/forge_jinr/Cut/He_500_cut.C",
    "/mnt/d/ubuntu_codes/jinr/forge_jinr/Cut/Li_500_cut.C",
    "/mnt/d/ubuntu_codes/jinr/forge_jinr/Cut/Be_500_cut.C"
};
const char* kCutNames[4] = { "H_500_cut", "He_500_cut", "Li_500_cut", "Be_500_cut" };
const int   kCutColors[4] = { kBlack, kRed, kBlue, kGreen + 2 };

struct EventAnalysis {
    bool   valid    = false;
    double baseline = 0.0;
    double k1       = -1.0;   // CFD 正阈值点（上穿）
    double k2       = -1.0;   // CFD 过零点（正->负）
    double k3       = -1.0;   // CFD 负阈值点（下穿）
    double T_pos    = 0.0;
    double T_neg    = 0.0;
    int    i_pos    = -1;
    int    i_neg    = -1;
    double rise     = 0.0;
    double q_fast   = 0.0;
    double q_slow   = 0.0;
    double pid      = 0.0;
    int    cutIdx   = -1;
};

// ---------------------------------------------------------------------------
// 快滤波 FF + CFD 曲线
// ---------------------------------------------------------------------------
static void compute_ff_cfd(const std::vector<double>& sig, int len,
                           std::vector<double>& FF, std::vector<double>& CFD)
{
    std::vector<double> pref(len + 1, 0.0);
    for (int m = 1; m <= len; ++m)
        pref[m] = pref[m - 1] + sig[m - 1];

    FF.assign(len, 0.0);
    for (int i = 0; i < len; ++i) {
        int a1 = i - FL + 1;
        double s1 = pref[i + 1] - pref[std::max(0, a1)];
        int b2 = i - (FL + FG);
        double s2 = 0.0;
        if (b2 >= 0) {
            int a2 = i - (2 * FL + FG - 1);
            s2 = pref[b2 + 1] - pref[std::max(0, a2)];
        }
        FF[i] = s1 - s2;
    }

    double scale = 1.0 - (double)CFD_W / 8.0;
    CFD.assign(len, 0.0);
    for (int i = CFD_D; i < len; ++i)
        CFD[i] = FF[i] * scale - FF[i - CFD_D];
}

// ---------------------------------------------------------------------------
// 浮点窗积分
// ---------------------------------------------------------------------------
static double window_integral(const std::vector<double>& sig, int len,
                              double t_start, double t_end)
{
    if (t_start < 0.0) t_start = 0.0;
    if (t_end > (double)(len - 1)) t_end = (double)(len - 1);
    if (t_end <= t_start) return 0.0;

    int ia = (int)std::floor(t_start);
    int ib = (int)std::floor(t_end);
    double fa = t_start - (double)ia;
    double fb = t_end - (double)ib;

    if (ia == ib)
        return sig[ia] * (t_end - t_start);

    double s = sig[ia] * (1.0 - fa);
    for (int i = ia + 1; i < ib; ++i)
        s += sig[i];
    s += sig[ib] * fb;
    return s;
}

// ---------------------------------------------------------------------------
// 单事件分析
// ---------------------------------------------------------------------------
EventAnalysis analyze_event(const UShort_t* samples, int len)
{
    EventAnalysis a;
    if (len < MA_W + 2) return a;

    // ---- 1) 基线 ----
    int nBase = std::min(N_BASELINE, len);
    double baseline = 0.0;
    for (int i = 0; i < nBase; ++i) baseline += (double)samples[i];
    baseline /= (double)nBase;

    std::vector<double> sig(len, 0.0);
    for (int i = 0; i < len; ++i) sig[i] = (double)samples[i] - baseline;

    // 自动极性：保证脉冲为正（CFD 先正峰后负谷）
    double minV = 0.0, maxV = 0.0;
    for (int i = 0; i < len; ++i) {
        if (sig[i] < minV) minV = sig[i];
        if (sig[i] > maxV) maxV = sig[i];
    }
    if (std::fabs(minV) > std::fabs(maxV)) {
        for (int i = 0; i < len; ++i) sig[i] = -sig[i];
    }

    // ---- 2) FF + CFD ----
    std::vector<double> FF, CFD;
    compute_ff_cfd(sig, len, FF, CFD);

    // ---- 3) 正峰 / 负谷 ----
    int lo = CFD_D;
    int hi = len - 1;

    int i_pos = lo, i_neg = lo;
    for (int i = lo; i <= hi; ++i) {
        if (CFD[i] > CFD[i_pos]) i_pos = i;
        if (CFD[i] < CFD[i_neg]) i_neg = i;
    }
    if (i_pos >= i_neg) return a;

    double peakPos = CFD[i_pos];
    double peakNeg = CFD[i_neg];
    if (peakPos <= 0.0 || peakNeg >= 0.0) return a;

    double thrPos = std::min(CFD_THR, 0.5 * peakPos);
    double thrNeg = std::max(-CFD_THR, 0.5 * peakNeg);
    if (thrPos <= 0.0 || thrNeg >= 0.0) return a;

    // ---- 5) k1：从 i_pos 向左上穿 +thrPos ----
    double k1 = -1.0;
    for (int j = i_pos; j > lo; --j) {
        if (CFD[j] >= thrPos && CFD[j - 1] < thrPos) {
            double denom = CFD[j] - CFD[j - 1];
            if (std::fabs(denom) > 1e-12)
                k1 = (double)(j - 1) + (thrPos - CFD[j - 1]) / denom;
            break;
        }
    }
    if (k1 < 0.0) return a;

    // ---- 6) k2：i_pos 与 i_neg 之间正->负过零 ----
    double k2 = -1.0;
    for (int j = i_pos; j < i_neg; ++j) {
        if (CFD[j] >= 0.0 && CFD[j + 1] < 0.0) {
            double denom = CFD[j + 1] - CFD[j];
            if (std::fabs(denom) > 1e-12)
                k2 = (double)j + (0.0 - CFD[j]) / denom;
            break;
        }
    }
    if (k2 < 0.0) return a;

    // ---- 7) k3：以负谷 i_neg 为基准，向右离开 -thrNeg 的交点 ----
    double k3 = -1.0;
    for (int j = i_neg; j < hi; ++j) {
        if (CFD[j] < thrNeg && CFD[j + 1] >= thrNeg) {
            double denom = CFD[j + 1] - CFD[j];
            if (std::fabs(denom) > 1e-12)
                k3 = (double)j + (thrNeg - CFD[j]) / denom;
            break;
        }
    }
    // 兜底：若右侧未回升，从 i_neg 向左找进入负阈的位置
    if (k3 < 0.0) {
        for (int j = i_neg; j > i_pos; --j) {
            if (CFD[j] <= thrNeg && CFD[j - 1] > thrNeg) {
                double denom = CFD[j] - CFD[j - 1];
                if (std::fabs(denom) > 1e-12)
                    k3 = (double)(j - 1) + (thrNeg - CFD[j - 1]) / denom;
                break;
            }
        }
    }
    if (k3 < 0.0) return a;
    if (k1 > k2 || k2 > k3) return a;

    double rise = (k3 - k1) * SAMPLE_NS;
    if (rise < 0.0) rise = 0.0;

    // ---- 8) 门积分 ----
    double q_fast = window_integral(sig, len, k2, k2 + D_FAST);
    double q_slow = window_integral(sig, len, k2 + D_FAST, k2 + D_SLOW);
    double q_total = q_fast + q_slow;
    double pid = (q_total != 0.0) ? (1.0 - q_fast / q_total) : 0.0;

    a.valid    = true;
    a.baseline = baseline;
    a.k1 = k1; a.k2 = k2; a.k3 = k3;
    a.T_pos = thrPos; a.T_neg = thrNeg;
    a.i_pos = i_pos; a.i_neg = i_neg;
    a.rise = rise;
    a.q_fast = q_fast; a.q_slow = q_slow;
    a.pid = pid;
    return a;
}
void view_waveforms_new(const char* baseDir = "/mnt/d/ubuntu_codes/jinr/data/PSD",
                        int runLo = 158, int runHi = 173)
{
    // ---- 加载 4 个 cut ----
    TCutG *cuts[4] = {nullptr, nullptr, nullptr, nullptr};
    for (int c = 0; c < 4; ++c) {
        gROOT->Macro(kCutMacros[c]);
        cuts[c] = (TCutG*)gROOT->FindObject(kCutNames[c]);
        if (!cuts[c]) {
            std::cerr << "Cannot find TCutG '" << kCutNames[c]
                      << "' after loading " << kCutMacros[c] << "\n";
            return;
        }
    }

    // ---- TChain + friend ----
    TChain *chain  = new TChain("tree");
    TChain *gChain = new TChain("tree");

    chain->Add(TString::Format("%s/out0341_0342_d2.root", baseDir));
    gChain->Add(TString::Format("%s/out0341_0342_gagg.root", baseDir));
    chain->AddFriend(gChain, "gagg");

    Long64_t nAll = chain->GetEntries();
    if (nAll <= 0) {
        std::cerr << "Chain has no entries\n";
        return;
    }
    std::cout << "Chain entries: " << nAll << "\n";

    // ---- 主树分支 ----
    Int_t    num = 0;
    Double_t d2_fs[kMaxMul] = {0};
    Double_t d2_bs[kMaxMul] = {0};
    Double_t d2_e [kMaxMul] = {0};
    Double_t d2_t [kMaxMul] = {0};
    Double_t d2_x [kMaxMul] = {0};
    Double_t d2_y [kMaxMul] = {0};
    Double_t d2_z [kMaxMul] = {0};
    Int_t    d2_mt[kMaxMul] = {0};
    Double_t d2_ed[kMaxMul] = {0};

    chain->SetBranchAddress("num", &num);
    if (chain->GetBranch("front_strip")) chain->SetBranchAddress("front_strip", d2_fs);
    if (chain->GetBranch("back_strip"))  chain->SetBranchAddress("back_strip",  d2_bs);
    if (chain->GetBranch("energy"))      chain->SetBranchAddress("energy",      d2_e);
    if (chain->GetBranch("time"))        chain->SetBranchAddress("time",        d2_t);
    if (chain->GetBranch("x"))           chain->SetBranchAddress("x",           d2_x);
    if (chain->GetBranch("y"))           chain->SetBranchAddress("y",           d2_y);
    if (chain->GetBranch("z"))           chain->SetBranchAddress("z",           d2_z);
    if (chain->GetBranch("merge_tag"))   chain->SetBranchAddress("merge_tag",   d2_mt);
    if (chain->GetBranch("energy_diff")) chain->SetBranchAddress("energy_diff", d2_ed);

    // ---- friend 树分支 ----
    Bool_t   g_valid  = false;
    Double_t g_time   = 0;
    Int_t    g_energy = 0;
    Int_t    g_length = 0;
    UShort_t g_samples[kMaxSamples] = {0};
    Bool_t   g_oor    = false;

    chain->SetBranchAddress("gagg.valid",        &g_valid);
    chain->SetBranchAddress("gagg.time",         &g_time);
    chain->SetBranchAddress("gagg.energy",       &g_energy);
    chain->SetBranchAddress("gagg.length",       &g_length);
    chain->SetBranchAddress("gagg.samples",      g_samples);
    chain->SetBranchAddress("gagg.out_of_range", &g_oor);

    // ---- 筛选 ----
    std::cout << "Scanning " << nAll << " entries ...\n";
    std::vector<Long64_t> goodEntries;
    goodEntries.reserve(100000);

    Long64_t nPass = 0;
    for (Long64_t i = 0; i < nAll; ++i) {
        chain->GetEntry(i);
        if ((i + 1) % 200000 == 0 || i + 1 == nAll) {
            std::cout << "\r  scanned " << (i + 1) << " / " << nAll
                      << "  (pass=" << nPass << ")   " << std::flush;
        }
        if (num != 1)          continue;
        if (!g_valid)          continue;
        if (g_length <= 0)     continue;
        if (num > kMaxMul)     continue;

        int len = g_length;
        if (len < 0) len = 0;
        if (len > kMaxSamples) len = kMaxSamples;
        EventAnalysis a = analyze_event(g_samples, len);
        if (!a.valid) continue;

        ++nPass;
        goodEntries.push_back(i);
    }
    std::cout << "\nScan done. Good events: " << goodEntries.size() << "\n";

    if (goodEntries.empty()) {
        std::cerr << "No events pass. Nothing to display.\n";
        return;
    }

    // ---- 直方图 ----
    TH2D *hRise = new TH2D("hRise",
        "Rise time vs Energy;Energy (ADC);Rise time (ns)",
        1000, 0, 30000, 500, 0, 1000);
    hRise->SetDirectory(0);

    TH2D *hPid = new TH2D("hPid",
        "PID vs Energy;Energy (ADC);PID = 1 - Q_fast/(Q_fast+Q_slow)",
        1000, 0, 30000, 1000, 0.0, 1.0);
    hPid->SetDirectory(0);

    TH2D *hCut = new TH2D("hCut",
        "d2.e[0] vs gagg.energy;gagg.energy;d2.e[0]",
        1000, 0, 30000, 1000, 0, 50000);
    hCut->SetDirectory(0);

    TH2D *hCutAll = new TH2D("hCutAll",
        "gagg.energy vs d2.energy[0] (all selected);gagg.energy (ADC);d2.energy[0] (ADC)",
        1000, 0, 30000, 1000, 0, 50000);
    hCutAll->SetDirectory(0);

    std::vector<EventAnalysis> anaAll(goodEntries.size());
    std::vector<double> gxCut[4], gyRiseCut[4], gyPidCut[4];

    std::cout << "Pre-computing analysis for " << goodEntries.size() << " events ...\n";
    for (size_t j = 0; j < goodEntries.size(); ++j) {
        chain->GetEntry(goodEntries[j]);
        int len = g_length;
        if (len < 0) len = 0;
        if (len > kMaxSamples) len = kMaxSamples;

        EventAnalysis a = analyze_event(g_samples, len);
        anaAll[j] = a;

        int cidx = -1;
        for (int c = 0; c < 4; ++c) {
            if (cuts[c]->IsInside((double)g_energy, d2_e[0])) {
                cidx = c;
                break;
            }
        }
        anaAll[j].cutIdx = cidx;

        if (cidx >= 0) hCut->Fill((double)g_energy, d2_e[0]);
        hCutAll->Fill((double)g_energy, d2_e[0]);
        if (a.valid) {
            hRise->Fill((double)g_energy, a.rise);
            hPid->Fill((double)g_energy, a.pid);
            if (cidx >= 0) {
                gxCut[cidx].push_back((double)g_energy);
                gyRiseCut[cidx].push_back(a.rise);
                gyPidCut[cidx].push_back(a.pid);
            }
        }
        if ((j + 1) % 500 == 0 || j + 1 == goodEntries.size()) {
            std::cout << "\r  " << (j + 1) << " / " << goodEntries.size() << std::flush;
        }
    }
    std::cout << "\nPre-compute done.\n";

    // ---- TGraph ----
    TGraph *grRiseCut[4]    = {nullptr, nullptr, nullptr, nullptr};
    TGraph *grPidCut[4]     = {nullptr, nullptr, nullptr, nullptr};
    TGraph *grPidRiseCut[4] = {nullptr, nullptr, nullptr, nullptr};
    for (int c = 0; c < 4; ++c) {
        int npts = (int)gxCut[c].size();
        grRiseCut[c]    = new TGraph(npts);
        grPidCut[c]     = new TGraph(npts);
        grPidRiseCut[c] = new TGraph(npts);
        grRiseCut[c]->SetName(TString::Format("grRise_%s", kCutNames[c]));
        grPidCut[c]->SetName(TString::Format("grPid_%s", kCutNames[c]));
        grPidRiseCut[c]->SetName(TString::Format("grPidRise_%s", kCutNames[c]));
        for (int p = 0; p < npts; ++p) {
            grRiseCut[c]->SetPoint(p, gxCut[c][p], gyRiseCut[c][p]);
            grPidCut[c]->SetPoint(p, gxCut[c][p], gyPidCut[c][p]);
            grPidRiseCut[c]->SetPoint(p, gyRiseCut[c][p], gyPidCut[c][p]);
        }
        for (TGraph* g : {grRiseCut[c], grPidCut[c], grPidRiseCut[c]}) {
            g->SetMarkerStyle(20);
            g->SetMarkerSize(0.6);
            g->SetMarkerColor(kCutColors[c]);
        }
    }

    // ---- 画布 ----
    TCanvas *c = new TCanvas("cview", "Event waveform + analysis", 1200, 900);
    c->Divide(2, 2);
    TCanvas *c2 = new TCanvas("cQ", "Cut maps / rise / PID", 1200, 900);
    c2->Divide(2, 2);
    TCanvas *c3 = new TCanvas("c3", "CFD curve / PID vs rise time", 1200, 600);
    c3->Divide(2, 1);

    TGraph *gWave = new TGraph(); gWave->SetName("gWave"); gWave->SetLineColor(kBlue); gWave->SetLineWidth(1);
    TGraph *gFF   = new TGraph(); gFF->SetName("gFF");     gFF->SetLineColor(kRed);  gFF->SetLineWidth(1);
    TGraph *gCFD  = new TGraph(); gCFD->SetName("gCFD");   gCFD->SetLineColor(kBlue); gCFD->SetLineWidth(2);

    TMarker *mRise    = new TMarker(0, 0, 29); mRise->SetMarkerColor(kRed);    mRise->SetMarkerSize(2.0);
    TMarker *mPid     = new TMarker(0, 0, 29); mPid->SetMarkerColor(kRed);     mPid->SetMarkerSize(2.0);
    TMarker *mCut     = new TMarker(0, 0, 29); mCut->SetMarkerColor(kRed);     mCut->SetMarkerSize(2.5);
    TMarker *mPidRise = new TMarker(0, 0, 29); mPidRise->SetMarkerColor(kRed); mPidRise->SetMarkerSize(2.0);

    TLegend *legRise = new TLegend(0.7, 0.75, 0.9, 0.9); legRise->SetBorderSize(0); legRise->SetFillStyle(0);
    TLegend *legPid  = new TLegend(0.7, 0.75, 0.9, 0.9); legPid->SetBorderSize(0);  legPid->SetFillStyle(0);
    TLegend *legPidRise = new TLegend(0.7, 0.75, 0.9, 0.9); legPidRise->SetBorderSize(0); legPidRise->SetFillStyle(0);
    for (int cc = 0; cc < 4; ++cc) {
        legRise->AddEntry(grRiseCut[cc], kCutNames[cc], "p");
        legPid->AddEntry(grPidCut[cc], kCutNames[cc], "p");
        legPidRise->AddEntry(grPidRiseCut[cc], kCutNames[cc], "p");
    }

    Long64_t cur = 0;
    bool done = false;

    while (!done && cur >= 0 && (size_t)cur < goodEntries.size()) {
        Long64_t rawEntry = goodEntries[cur];
        chain->GetEntry(rawEntry);

        int len = g_length;
        if (len < 0) len = 0;
        if (len > kMaxSamples) len = kMaxSamples;

        const EventAnalysis &a = anaAll[cur];

        // 重新构造 sig 用于显示（与 analyze_event 极性一致）
        std::vector<double> sig(len, 0.0);
        for (int i = 0; i < len; ++i)
            sig[i] = (double)g_samples[i] - a.baseline;
        // 若分析时翻转了极性，这里也要一致（用简单判别）
        {
            double minV = 0.0, maxV = 0.0;
            for (int i = 0; i < len; ++i) {
                if (sig[i] < minV) minV = sig[i];
                if (sig[i] > maxV) maxV = sig[i];
            }
            if (std::fabs(minV) > std::fabs(maxV)) {
                for (int i = 0; i < len; ++i) sig[i] = -sig[i];
            }
        }
        std::vector<double> FF, CFD;
        compute_ff_cfd(sig, len, FF, CFD);

        gWave->Set(0);
        for (int k = 0; k < len; ++k)
            gWave->SetPoint(gWave->GetN(), k, g_samples[k]);
        gWave->SetTitle(TString::Format(
            "GoodEvt %lld / %zu (raw %lld, num=%d, E_gagg=%d, E_d2=%.1f, t=%.3f);Sample index;ADC",
            (long long)cur, goodEntries.size(), (long long)rawEntry,
            num, g_energy, d2_e[0], g_time));

        gFF->Set(0);
        for (int k = 0; k < len; ++k)
            gFF->SetPoint(gFF->GetN(), k, FF[k]);
        gFF->SetTitle(TString::Format(
            "Fast filter FF (FL=%d, FG=%d);Sample index;FF (ADC)", FL, FG));

        gCFD->Set(0);
        for (int k = 0; k < len; ++k)
            gCFD->SetPoint(gCFD->GetN(), k, CFD[k]);
        gCFD->SetTitle("CFD curve (Pixie-16);Sample index;CFD");

        if (a.valid) {
            mRise->SetX((double)g_energy);  mRise->SetY(a.rise);
            mPid->SetX((double)g_energy);   mPid->SetY(a.pid);
            mPidRise->SetX(a.rise);         mPidRise->SetY(a.pid);
        }
        mCut->SetX((double)g_energy);
        mCut->SetY(d2_e[0]);

        // ================= c =================
        c->cd(1);
        c->GetPad(1)->SetGrid();
        gWave->Draw("AL");
        if (a.valid) {
            double ymin = gPad->GetUymin();
            double ymax = gPad->GetUymax();
            struct VL { double x; int color; TString label; };
            VL vls[] = {
                { a.k1,             kOrange + 2, TString::Format("k1=%.1f", a.k1) },
                { a.k2,             kRed,        TString::Format("k2=%.1f", a.k2) },
                { a.k3,             kMagenta + 2,TString::Format("k3=%.1f", a.k3) },
                { a.k2 + D_FAST,    kBlue,       TString::Format("k2+%d", D_FAST) },
                { a.k2 + D_SLOW,    kGreen + 2,  TString::Format("k2+%d", D_SLOW) },
            };
            for (const VL& v : vls) {
                if (v.x < 0 || v.x >= len) continue;
                TLine *ln = new TLine(v.x, ymin, v.x, ymax);
                ln->SetLineColor(v.color);
                ln->SetLineWidth(2);
                ln->Draw("SAME");
                TText *tt = new TText(v.x, ymax - 0.06 * (ymax - ymin), v.label);
                tt->SetTextColor(v.color);
                tt->SetTextSize(0.03);
                tt->SetTextAlign(12);
                tt->Draw("SAME");
            }
        }

        c->cd(2);
        c->GetPad(2)->SetGrid();
        gFF->Draw("AL");
        {
            double xmin = gPad->GetUxmin();
            double xmax = gPad->GetUxmax();
            double ymin = gPad->GetUymin();
            double ymax = gPad->GetUymax();
            TLine *zero = new TLine(xmin, 0, xmax, 0);
            zero->SetLineColor(kGray + 1);
            zero->SetLineStyle(2);
            zero->Draw("SAME");
            if (a.valid) {
                struct VL { double x; int color; TString label; };
                VL vls[] = {
                    { a.k1, kOrange + 2, TString::Format("k1=%.1f", a.k1) },
                    { a.k2, kRed,        TString::Format("k2=%.1f", a.k2) },
                    { a.k3, kMagenta + 2,TString::Format("k3=%.1f", a.k3) },
                };
                for (const VL& v : vls) {
                    if (v.x < 0 || v.x >= len) continue;
                    TLine *ln = new TLine(v.x, ymin, v.x, ymax);
                    ln->SetLineColor(v.color);
                    ln->SetLineWidth(2);
                    ln->Draw("SAME");
                    TText *tt = new TText(v.x, ymax - 0.06 * (ymax - ymin), v.label);
                    tt->SetTextColor(v.color);
                    tt->SetTextSize(0.03);
                    tt->SetTextAlign(12);
                    tt->Draw("SAME");
                }
            }
        }

        c->cd(3);
        c->GetPad(3)->SetGrid();
        hRise->Draw("COLZ");
        if (a.valid) mRise->Draw("SAME");

        c->cd(4);
        c->GetPad(4)->SetGrid();
        hPid->Draw("COLZ");
        if (a.valid) mPid->Draw("SAME");
        c->Update();

        // ================= c2 =================
        c2->cd(1);
        c2->GetPad(1)->SetGrid();
        hCutAll->Draw("COLZ");
        mCut->Draw("SAME");

        c2->cd(2);
        c2->GetPad(2)->SetGrid();
        hCut->Draw("COLZ");

        c2->cd(3);
        c2->GetPad(3)->SetGrid();
        {
            bool first = true;
            for (int cc = 0; cc < 4; ++cc) {
                if (grRiseCut[cc]->GetN() <= 0) continue;
                if (first) {
                    grRiseCut[cc]->Draw("AP");
                    grRiseCut[cc]->SetTitle("Rise time vs Energy (by cut);Energy (ADC);Rise time (ns)");
                    grRiseCut[cc]->SetMinimum(0.0);
                    grRiseCut[cc]->SetMaximum(1000.0);
                    grRiseCut[cc]->GetXaxis()->SetLimits(0.0, 30000.0);
                    first = false;
                } else {
                    grRiseCut[cc]->Draw("P SAME");
                }
            }
            legRise->Draw("SAME");
        }

        c2->cd(4);
        c2->GetPad(4)->SetGrid();
        {
            bool first = true;
            for (int cc = 0; cc < 4; ++cc) {
                if (grPidCut[cc]->GetN() <= 0) continue;
                if (first) {
                    grPidCut[cc]->Draw("AP");
                    grPidCut[cc]->SetTitle("PID vs Energy (by cut);Energy (ADC);PID");
                    grPidCut[cc]->SetMinimum(0.0);
                    grPidCut[cc]->SetMaximum(1.0);
                    grPidCut[cc]->GetXaxis()->SetLimits(0.0, 30000.0);
                    first = false;
                } else {
                    grPidCut[cc]->Draw("P SAME");
                }
            }
            legPid->Draw("SAME");
        }
        c2->Update();

        // ================= c3 =================
        c3->cd(1);
        c3->GetPad(1)->SetGrid();
        gCFD->Draw("AL");
        if (a.valid) {
            double xmin = gPad->GetUxmin();
            double xmax = gPad->GetUxmax();
            double ymin = gPad->GetUymin();
            double ymax = gPad->GetUymax();

            struct HL { double y; int color; TString label; };
            HL hls[] = {
                { 0.0,    kGray + 1,    "0" },
                { a.T_pos, kOrange + 2, TString::Format("+%.1f", a.T_pos) },
                { a.T_neg, kMagenta + 2,TString::Format("%.1f", a.T_neg) },
            };
            for (const HL& h : hls) {
                TLine *ln = new TLine(xmin, h.y, xmax, h.y);
                ln->SetLineColor(h.color);
                ln->SetLineWidth(1);
                ln->SetLineStyle(2);
                ln->Draw("SAME");
                TText *tt = new TText(xmin + 0.02 * (xmax - xmin), h.y, h.label);
                tt->SetTextColor(h.color);
                tt->SetTextSize(0.03);
                tt->SetTextAlign(11);
                tt->Draw("SAME");
            }

            struct VL { double x; int color; TString label; };
            VL vls[] = {
                { a.k1, kOrange + 2, TString::Format("k1=%.1f", a.k1) },
                { a.k2, kRed,        TString::Format("k2=%.1f", a.k2) },
                { a.k3, kMagenta + 2,TString::Format("k3=%.1f", a.k3) },
            };
            for (const VL& v : vls) {
                if (v.x < 0 || v.x >= len) continue;
                TLine *ln = new TLine(v.x, ymin, v.x, ymax);
                ln->SetLineColor(v.color);
                ln->SetLineWidth(2);
                ln->Draw("SAME");
                TText *tt = new TText(v.x, ymax - 0.06 * (ymax - ymin), v.label);
                tt->SetTextColor(v.color);
                tt->SetTextSize(0.03);
                tt->SetTextAlign(12);
                tt->Draw("SAME");
            }

            if (a.i_pos >= 0 && a.i_pos < len) {
                TMarker *mMax = new TMarker(a.i_pos, CFD[a.i_pos], 24);
                mMax->SetMarkerColor(kGreen + 2);
                mMax->SetMarkerSize(2.2);
                mMax->Draw("SAME");
                TText *tMax = new TText(a.i_pos, CFD[a.i_pos] + 0.10 * (ymax - ymin),
                                        TString::Format("max (%.1f, %.1f)", (double)a.i_pos, CFD[a.i_pos]));
                tMax->SetTextColor(kGreen + 2);
                tMax->SetTextSize(0.03);
                tMax->SetTextAlign(21);
                tMax->Draw("SAME");
            }
            if (a.i_neg >= 0 && a.i_neg < len) {
                TMarker *mMin = new TMarker(a.i_neg, CFD[a.i_neg], 25);
                mMin->SetMarkerColor(kBlue);
                mMin->SetMarkerSize(2.2);
                mMin->Draw("SAME");
                TText *tMin = new TText(a.i_neg, CFD[a.i_neg] - 0.10 * (ymax - ymin),
                                        TString::Format("min (%.1f, %.1f)", (double)a.i_neg, CFD[a.i_neg]));
                tMin->SetTextColor(kBlue);
                tMin->SetTextSize(0.03);
                tMin->SetTextAlign(23);
                tMin->Draw("SAME");
            }
        }

        c3->cd(2);
        c3->GetPad(2)->SetGrid();
        {
            bool first = true;
            for (int cc = 0; cc < 4; ++cc) {
                if (grPidRiseCut[cc]->GetN() <= 0) continue;
                if (first) {
                    grPidRiseCut[cc]->Draw("AP");
                    grPidRiseCut[cc]->SetTitle("PID vs Rise time (by cut);Rise time (ns);PID");
                    grPidRiseCut[cc]->SetMinimum(0.0);
                    grPidRiseCut[cc]->SetMaximum(1.0);
                    grPidRiseCut[cc]->GetXaxis()->SetLimits(0.0, 1000.0);
                    first = false;
                } else {
                    grPidRiseCut[cc]->Draw("P SAME");
                }
            }
            legPidRise->Draw("SAME");
            if (a.valid) mPidRise->Draw("SAME");
        }
        c3->Update();

        // ---- 交互 ----
        std::cout << "\n[GoodEvt " << cur << "/" << (goodEntries.size() - 1)
                  << "] 回车=下一个, p=上一个, q=退出, 数字=跳到该有效事件序号: "
                  << std::flush;

        std::string line;
        bool gotLine = false;
        while (!gotLine) {
            gSystem->ProcessEvents();
            fd_set fds;
            FD_ZERO(&fds);
            FD_SET(STDIN_FILENO, &fds);
            struct timeval tv;
            tv.tv_sec = 0;
            tv.tv_usec = 100000;
            int ret = select(STDIN_FILENO + 1, &fds, nullptr, nullptr, &tv);
            if (ret > 0 && FD_ISSET(STDIN_FILENO, &fds)) {
                if (std::getline(std::cin, line)) gotLine = true;
                else { gotLine = true; line = "q"; }
            }
            if (!c || c->IsZombie()) { gotLine = true; line = "q"; }
        }

        size_t b = line.find_first_not_of(" \t\r\n");
        if (b == std::string::npos) { ++cur; continue; }
        size_t e = line.find_last_not_of(" \t\r\n");
        std::string tok = line.substr(b, e - b + 1);

        if (tok == "q" || tok == "Q") {
            done = true;
        } else if (tok == "p" || tok == "P") {
            if (cur > 0) --cur;
            else std::cout << "(already at first good event)\n";
        } else {
            try {
                size_t pos = 0;
                long long v = std::stoll(tok, &pos);
                if (pos == tok.size() && v >= 0 && (size_t)v < goodEntries.size())
                    cur = v;
                else
                    std::cout << "Invalid good-event index: " << tok
                              << "  (range 0.." << (goodEntries.size() - 1) << ")\n";
            } catch (...) {
                std::cout << "Unknown command: " << tok << "\n";
            }
        }
    }

    std::cout << "\nDone.\n";
}
