// view_waveforms.C
// 用法：
//   root -l 'view_waveforms.C("/home/jinrdaq/root_data/exp", 158, 173)'
//
// 交互：
//   回车    -> 下一个有效事件
//   p       -> 上一个有效事件
//   q       -> 退出
//   数字 n  -> 跳到该有效事件序号 n（有效事件列表的序号，不是原始 entry）
//
// 画布 2x2：
//   pad(1) 左上：波形（标 k1/k2）
//   pad(2) 右上：移动平均导数
//   pad(3) 左下：上升时间 vs 能量
//   pad(4) 右下：1-Q1/Q2 vs 能量
//   第二画布（上下两 pad）：
//     上：Q2/Q3 vs 能量
//     下：Q/H vs 能量   （Q=整段扣基线积分，H=samples[k2]-baseline）
//
// 数据来源：
//   主树   : match/t0d2_%04d.root        ("tree", 分支 num/front_strip/back_strip/e/time/x/y/z/merge_tag/energy_diff)
//   friend : ingot/t0gagg_trace_%04d.root ("gagg", 分支 valid/time/energy/length/samples/out_of_range)
//
// 事件筛选：
//   d2.num == 1  &&  gagg.valid  &&  (d2.e[0], gagg.energy) 落在 cut/g3_4He_cut 内
//
// 说明：
//   筛选后事件数远小于原始 entry 数（8M+），程序先遍历整条链，把通过的 entry 号
//   记录到 vector<Long64_t> goodEntries 中；交互时用序号在 goodEntries 里定位，
//   然后 GetEntry(entry) 并读取 gagg friend 的对应分支。

#include <iostream>
#include <string>
#include <vector>
#include <cctype>
#include <cmath>
#include <algorithm>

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
#include "TCutG.h"
#include "TROOT.h"

constexpr int    W               = 100;
constexpr double kDiffThreshold  = 20.0;
constexpr int    kMaxSamples     = 5000;
constexpr int    kBasePoints     = 150;
constexpr int    kW2             = 300;   // Q2 窗口
constexpr int    kQ3Span         = 4000;  // Q3 窗口

constexpr int    kMaxMul   = 32;

// ---- 单个 cut 配置 ----
const char* kCutMacro = "/home/jinrdaq/jinr_ana/forge_jinr/Cut/H_cut.C";
const char* kCutName  = "H_cut";

struct EventAnalysis {
    bool   valid   = false;
    int    k1      = -1;
    int    k2      = -1;
    double baseline = 0.0;
    double rise    = 0.0;
    double Q1      = 0.0;
    double Q2      = 0.0;
    double oneMinusRatio = 0.0;
    double Q2_window = 0.0;
    double Q3_window = 0.0;
    double q2q3      = 0.0;
    double H         = 0.0;
    double QoverH    = 0.0;
};

EventAnalysis analyze_event(const UShort_t* samples, int len)
{
    EventAnalysis a;
    if (len <= 2 * W + 1) return a;

    int nBase = std::min(kBasePoints, len);
    double baseline = 0.0;
    for (int i = 0; i < nBase; ++i) baseline += (double)samples[i];
    baseline /= (double)nBase;

    std::vector<double> pref(len + 1, 0.0);
    for (int m = 1; m <= len; ++m)
        pref[m] = pref[m - 1] + (double)samples[m - 1];

    const int kMax = len - 1 - 2 * W;
    if (kMax < 0) return a;
    std::vector<double> D(kMax + 1, 0.0);
    for (int k = 0; k <= kMax; ++k) {
        double sumFront = pref[k + W + 1] - pref[k + 1];
        double sumBack  = pref[k + 2 * W + 1] - pref[k + W + 1];
        D[k] = (sumBack - sumFront) / (double)W;
    }

    int k1_raw = -1;
    for (int k = 0; k <= kMax; ++k) {
        if (D[k] >= kDiffThreshold) { k1_raw = k; break; }
    }
    if (k1_raw < 0) return a;

    int k2_raw = k1_raw;
    double dmax = D[k1_raw];
    for (int k = k1_raw; k <= kMax; ++k) {
        if (D[k] > dmax) { dmax = D[k]; k2_raw = k; }
    }

    int k1 = k1_raw + 2 * W;
    int k2 = k2_raw + 2 * W;
    if (k1 >= len) k1 = len - 1;
    if (k2 >= len) k2 = len - 1;
    if (k2 < k1) k2 = k1;

    double rise = (double)(k2 - k1);

    double Q1 = 0.0;
    for (int i = k1; i <= k2; ++i)
        Q1 += (double)samples[i] - baseline;

    double Q2 = 0.0;
    for (int i = 0; i < len; ++i)
        Q2 += (double)samples[i] - baseline;

    int q2Lo = k2;
    int q2Hi = std::min(len - 1, k2 + kW2);
    double Q2w = 0.0;
    for (int i = q2Lo; i <= q2Hi; ++i)
        Q2w += (double)samples[i] - baseline;

    double Q3w = 0.0;
    int q3Hi = std::min(len - 1, kQ3Span - 1);
    for (int i = q2Hi + 1; i <= q3Hi; ++i)
        Q3w += (double)samples[i] - baseline;

    double H = (double)samples[k2] - baseline;
    double QoverH = (H != 0.0) ? (Q2 / H) : 0.0;

    a.valid = true;
    a.k1 = k1; a.k2 = k2;
    a.baseline = baseline;
    a.rise = rise;
    a.Q1 = Q1; a.Q2 = Q2;
    a.oneMinusRatio = (Q2 != 0.0) ? (1.0 - Q1 / Q2) : 0.0;
    a.Q2_window = Q2w;
    a.Q3_window = Q3w;
    a.q2q3 = (Q3w != 0.0) ? (Q2w / Q3w) : 0.0;
    a.H = H;
    a.QoverH = QoverH;
    return a;
}

void view_waveforms(const char* baseDir = "/home/jinrdaq/root_data/exp",
                    int runLo = 158, int runHi = 173)
{
    // ---- 加载 cut 文件 ----
    gROOT->Macro(kCutMacro);
    TCutG *cut = (TCutG*)gROOT->FindObject(kCutName);
    if (!cut) {
        std::cerr << "Cannot find TCutG '" << kCutName
                  << "' after loading " << kCutMacro << "\n";
        return;
    }

    // ---- 建立 TChain + friend ----
    TChain *chain  = new TChain("tree");
    TChain *gChain = new TChain("tree");

    for (int i = runLo; i < runHi; ++i) {
        chain->Add(TString::Format("%s/match/t0d2_%04d.root", baseDir, i));
        gChain->Add(TString::Format("%s/ingot/t0gagg_trace_%04d.root", baseDir, i));
    }
    chain->AddFriend(gChain, "gagg");

    Long64_t nAll = chain->GetEntries();
    if (nAll <= 0) {
        std::cerr << "Chain has no entries\n";
        return;
    }
    std::cout << "Chain entries: " << nAll << "\n";

    // ---- 主树 (d2) 分支：名字与 tree->Print() 一致 ----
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
    if (chain->GetBranch("fs")) chain->SetBranchAddress("fs", d2_fs);
    if (chain->GetBranch("bs")) chain->SetBranchAddress("bs", d2_bs);
    if (chain->GetBranch("energy"))  chain->SetBranchAddress("energy",  d2_e);
    if (chain->GetBranch("t"))  chain->SetBranchAddress("t",  d2_t);
    if (chain->GetBranch("x"))  chain->SetBranchAddress("x",  d2_x);
    if (chain->GetBranch("y"))  chain->SetBranchAddress("y",  d2_y);
    if (chain->GetBranch("z"))  chain->SetBranchAddress("z",  d2_z);
    if (chain->GetBranch("mt")) chain->SetBranchAddress("mt", d2_mt);
    if (chain->GetBranch("ed")) chain->SetBranchAddress("ed", d2_ed);

    // ---- friend 树 (gagg) 分支 ----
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
    std::cout << "Scanning " << nAll << " entries for cut '" << kCutName << "' ...\n";
    std::vector<Long64_t> goodEntries;
    goodEntries.reserve(100000);


    std::cout << "nAll = " << nAll << "\n";
    std::cout << "Branch num  = " << chain->GetBranch("num")  << "\n";
    std::cout << "Branch gagg.valid = " << chain->GetBranch("gagg.valid") << "\n";
    std::cout << "Branch gagg.length= " << chain->GetBranch("gagg.length")<< "\n";

    // 打印前 5 个 entry 的原始值
    for (Long64_t i = 0; i < std::min<Long64_t>(5, nAll); ++i) {
        Long64_t got = chain->GetEntry(i);
        std::cout << "entry " << i
                << " got=" << got
                << " num=" << num
                << " g_valid=" << g_valid
                << " g_length=" << g_length
                << " g_energy=" << g_energy
                << " d2_e[0]=" << d2_e[0] << "\n";
    }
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
        if (num > kMaxMul) {
            std::cerr << "\nWARNING: num=" << num << " > kMaxMul=" << kMaxMul
                      << " at entry " << i << ", skipping\n";
            continue;
        }

        double best_e = d2_e[0];

        // if ( g_energy <10) continue;
        if (cut->IsInside((double)g_energy, best_e)) 
        {
            ++nPass;
            goodEntries.push_back(i);
        }

        
    }
    std::cout << "\nCut scan done. Good events: " << goodEntries.size() << "\n";

    if (goodEntries.empty()) {
        std::cerr << "No events pass the cut. Nothing to display.\n";
        return;
    }

    // ---- 全量计算分析图 ----
    TH2D *hRise = new TH2D("hRise",
        "Rise time vs Energy;Energy (ADC);Rise time (samples)",
        500, 0, 15000, 200, 0, 200);
    hRise->SetDirectory(0);

    TH2D *hRatio = new TH2D("hRatio",
        "1 - Q1/Q2 vs Energy;Energy (ADC);1 - Q1/Q2",
        500, 0, 15000, 1000, 0.8, 1.0);
    hRatio->SetDirectory(0);

    TH2D *hQ2Q3 = new TH2D("hQ2Q3",
        "Q2/Q3 vs Energy;Energy (ADC);Q2/Q3",
        500, 0, 15000, 1000, 0.0, 1.0);
    hQ2Q3->SetDirectory(0);

    TH2D *hQH = new TH2D("hQH",
        "Q/H vs Energy;Energy (ADC);Q/H (samples)",
        500, 0, 15000, 1000, 0.0, 3000.0);
    hQH->SetDirectory(0);

    TH2D *hCut = new TH2D("hCut",
        "d2.e[0] vs gagg.energy (with cut);gagg.energy;d2.e[0]",
        500, 0, 15000, 500, 0, 15000);
    hCut->SetDirectory(0);

    std::vector<EventAnalysis> anaAll(goodEntries.size());

    std::cout << "Pre-computing analysis for " << goodEntries.size() << " cut events ...\n";
    for (size_t j = 0; j < goodEntries.size(); ++j) {
        chain->GetEntry(goodEntries[j]);
        int len = g_length;
        if (len < 0) len = 0;
        if (len > kMaxSamples) len = kMaxSamples;

        EventAnalysis a = analyze_event(g_samples, len);
        anaAll[j] = a;
        hCut->Fill((double)g_energy, d2_e[0]);
        if (a.valid) {
            hRise->Fill((double)g_energy, a.rise);
            hRatio->Fill((double)g_energy, a.oneMinusRatio);
            hQ2Q3->Fill((double)g_energy, a.q2q3);
            hQH->Fill((double)g_energy, a.QoverH);
        }
        if ((j + 1) % 500 == 0 || j + 1 == goodEntries.size()) {
            std::cout << "\r  " << (j + 1) << " / " << goodEntries.size() << std::flush;
        }
    }
    std::cout << "\nPre-compute done.\n";

    // ---- 画布 2x2 ----
    TCanvas *c = new TCanvas("cview", "Event waveform + analysis", 1200, 900);
    c->Divide(2, 2);

    TGraph *gWave = new TGraph();
    gWave->SetName("gWave");
    gWave->SetLineColor(kBlue);
    gWave->SetLineWidth(1);

    TGraph *gDiff = new TGraph();
    gDiff->SetName("gDiff");
    gDiff->SetLineColor(kRed);
    gDiff->SetLineWidth(1);

    TMarker *mRise = new TMarker(0, 0, 29);
    mRise->SetMarkerColor(kRed);
    mRise->SetMarkerSize(2.0);

    TMarker *mRatio = new TMarker(0, 0, 29);
    mRatio->SetMarkerColor(kRed);
    mRatio->SetMarkerSize(2.0);

    TMarker *mQ2Q3 = new TMarker(0, 0, 29);
    mQ2Q3->SetMarkerColor(kRed);
    mQ2Q3->SetMarkerSize(2.0);

    TMarker *mQH = new TMarker(0, 0, 29);
    mQH->SetMarkerColor(kRed);
    mQH->SetMarkerSize(2.0);

    TCanvas *c2 = new TCanvas("cQ", "Q2/Q3 and Q/H vs Energy", 900, 1000);
    c2->Divide(1, 2);

    std::vector<double> pref(kMaxSamples + 1, 0.0);

    Long64_t cur = 0;
    bool done = false;

    while (!done && cur >= 0 && (size_t)cur < goodEntries.size()) {
        Long64_t rawEntry = goodEntries[cur];
        chain->GetEntry(rawEntry);

        int len = g_length;
        if (len < 0) len = 0;
        if (len > kMaxSamples) len = kMaxSamples;

        // ---- 波形 ----
        gWave->Set(0);
        for (int k = 0; k < len; ++k)
            gWave->SetPoint(gWave->GetN(), k, g_samples[k]);
        gWave->SetTitle(TString::Format(
            "GoodEvt %lld / %zu (raw %lld, num=%d, E_gagg=%d, E_d2=%.1f, t=%.3f);Sample index;ADC",
            (long long)cur, goodEntries.size(), (long long)rawEntry,
            num, g_energy, d2_e[0], g_time));

        // ---- 导数 ----
        pref[0] = 0.0;
        for (int m = 1; m <= len; ++m)
            pref[m] = pref[m - 1] + (double)g_samples[m - 1];

        gDiff->Set(0);
        const int kMax = len - 1 - 2 * W;
        if (kMax < 0) {
            gDiff->SetTitle(TString::Format(
                "Moving-average derivative (W=%d): event too short (len=%d < %d);Sample index;D (ADC/sample)",
                W, len, 2 * W + 1));
        } else {
            for (int k = 0; k <= kMax; ++k) {
                double sumFront = pref[k + W + 1] - pref[k + 1];
                double sumBack  = pref[k + 2 * W + 1] - pref[k + W + 1];
                double d = (sumBack - sumFront) / (double)W;
                gDiff->SetPoint(gDiff->GetN(), k, d);
            }
            gDiff->SetTitle(TString::Format(
                "Moving-average derivative (W=%d), D[k]=[sum(s[k+%d..k+%d]) - sum(s[k+1..k+%d])]/%d;Sample index;D (ADC/sample)",
                W, W + 1, 2 * W, W, W));
        }

        // ---- 分析结果 ----
        const EventAnalysis &a = anaAll[cur];
        if (a.valid) {
            std::cout << "\n  GoodEvt " << cur << " (raw " << rawEntry << ")"
                      << ": num=" << num
                      << ", E_gagg=" << g_energy
                      << ", E_d2[0]=" << d2_e[0]
                      << ", k1=" << a.k1 << ", k2=" << a.k2
                      << ", rise=" << a.rise
                      << ", baseline=" << a.baseline
                      << ", Q1=" << a.Q1 << ", Q2=" << a.Q2
                      << ", 1-Q1/Q2=" << a.oneMinusRatio
                      << ", Q2w=" << a.Q2_window
                      << ", Q3w=" << a.Q3_window
                      << ", Q2/Q3=" << a.q2q3
                      << ", H=" << a.H
                      << ", Q/H=" << a.QoverH << "\n";
            mRise->SetX((double)g_energy);  mRise->SetY(a.rise);
            mRatio->SetX((double)g_energy); mRatio->SetY(a.oneMinusRatio);
            mQ2Q3->SetX((double)g_energy);  mQ2Q3->SetY(a.q2q3);
            mQH->SetX((double)g_energy);    mQH->SetY(a.QoverH);
        } else {
            std::cout << "\n  GoodEvt " << cur << " (raw " << rawEntry
                      << "): invalid (no D[k] >= " << kDiffThreshold
                      << " or too short)\n";
        }

        // ---- pad 1 ----
        c->cd(1);
        c->GetPad(1)->SetGrid();
        gWave->Draw("AL");
        if (a.valid) {
            double ymin = gPad->GetUymin();
            double ymax = gPad->GetUymax();
            int k1w = a.k1, k2w = a.k2;
            if (k1w >= 0 && k1w < len) {
                TLine *l1w = new TLine(k1w, ymin, k1w, ymax);
                l1w->SetLineColor(kOrange + 2);
                l1w->SetLineWidth(2);
                l1w->Draw("SAME");
                TText *t1 = new TText(k1w, ymax * 0.95,
                                      TString::Format("k1=%d", k1w));
                t1->SetTextColor(kOrange + 2);
                t1->SetTextSize(0.03);
                t1->Draw("SAME");
            }
            if (k2w >= 0 && k2w < len) {
                TLine *l2w = new TLine(k2w, ymin, k2w, ymax);
                l2w->SetLineColor(kMagenta + 2);
                l2w->SetLineWidth(2);
                l2w->Draw("SAME");
                TText *t2 = new TText(k2w, ymax * 0.90,
                                      TString::Format("k2=%d", k2w));
                t2->SetTextColor(kMagenta + 2);
                t2->SetTextSize(0.03);
                t2->Draw("SAME");
            }
        }

        // ---- pad 2 ----
        c->cd(2);
        c->GetPad(2)->SetGrid();
        gDiff->Draw("AL");
        if (kMax >= 0) {
            TLine *zero = new TLine(0, 0, kMax, 0);
            zero->SetLineColor(kGray + 1);
            zero->SetLineStyle(2);
            zero->Draw("SAME");
            TLine *thr = new TLine(0, kDiffThreshold, kMax, kDiffThreshold);
            thr->SetLineColor(kGreen + 2);
            thr->SetLineStyle(3);
            thr->Draw("SAME");
            if (a.valid) {
                int k1raw = a.k1 - 2 * W;
                int k2raw = a.k2 - 2 * W;
                if (k1raw >= 0 && k1raw <= kMax) {
                    TLine *l1 = new TLine(k1raw, -1e6, k1raw, 1e6);
                    l1->SetLineColor(kOrange + 2);
                    l1->Draw("SAME");
                }
                if (k2raw >= 0 && k2raw <= kMax) {
                    TLine *l2 = new TLine(k2raw, -1e6, k2raw, 1e6);
                    l2->SetLineColor(kMagenta + 2);
                    l2->Draw("SAME");
                }
            }
        }

        // ---- pad 3 ----
        c->cd(3);
        c->GetPad(3)->SetGrid();
        hRise->Draw("COLZ");
        if (a.valid) mRise->Draw("SAME");

        // ---- pad 4 ----
        c->cd(4);
        c->GetPad(4)->SetGrid();
        hRatio->Draw("COLZ");
        if (a.valid) mRatio->Draw("SAME");

        c->Update();

        // ---- 第二画布 ----
        c2->cd(1);
        c2->GetPad(1)->SetGrid();
        hQ2Q3->Draw("COLZ");
        if (a.valid) mQ2Q3->Draw("SAME");

        c2->cd(2);
        c2->GetPad(2)->SetGrid();
        hQH->Draw("COLZ");
        if (a.valid) mQH->Draw("SAME");

        c2->Update();

        // ---- 交互 ----
        std::cout << "\n[GoodEvt " << cur << "/" << (goodEntries.size() - 1)
                  << "] 回车=下一个, p=上一个, q=退出, 数字=跳到该有效事件序号: "
                  << std::flush;
        std::string line;
        if (!std::getline(std::cin, line)) break;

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
                              << " (range 0.." << (goodEntries.size() - 1) << ")\n";
            } catch (...) {
                std::cout << "Unknown command: " << tok << "\n";
            }
        }
    }

    std::cout << "\nDone.\n";
}