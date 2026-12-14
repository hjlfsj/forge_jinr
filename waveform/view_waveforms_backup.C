// view_waveforms.C
// 用法：
//   root -l 'view_waveforms.C("/path/to/file.root")'
//
// 交互：
//   回车    -> 下一个事件
//   p       -> 上一个事件
//   q       -> 退出
//   数字 n  -> 跳到事件号 n
//
// 画布 2x2：
//   pad(1) 左上：波形（标 k1/k2）
//   pad(2) 右上：移动平均导数
//   pad(3) 左下：上升时间 vs 能量
//   pad(4) 右下：1-Q1/Q2 vs 能量
//   第二画布（上下两 pad）：
//     上：Q2/Q3 vs 能量
//     下：Q/H vs 能量   （Q=整段扣基线积分，H=samples[k2]-baseline）

#include <iostream>
#include <string>
#include <vector>
#include <cctype>
#include <cmath>
#include <algorithm>

#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TString.h"
#include "TStyle.h"
#include "TLine.h"
#include "TMarker.h"
#include "TText.h"

constexpr int    W               = 100;
constexpr double kDiffThreshold  = 20.0;
constexpr int    kMaxSamples     = 5000;
constexpr int    kBasePoints     = 150;
constexpr int    kW2             = 300;   // Q2 窗口
constexpr int    kQ3Span         = 4000;  // Q3 窗口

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
    double H         = 0.0;   // samples[k2] - baseline
    double QoverH    = 0.0;   // Q2 / H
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

    // Q2_window: [k2, k2+W2]
    int q2Lo = k2;
    int q2Hi = std::min(len - 1, k2 + kW2);
    double Q2w = 0.0;
    for (int i = q2Lo; i <= q2Hi; ++i)
        Q2w += (double)samples[i] - baseline;

    // Q3_window: [k2+W2, 4000]
    // int q3Lo = std::max(0, k2 - kQ3Span);
    // int q3Hi = k2;
    double Q3w = 0.0;
    for (int i = q2Hi+1; i <= 4000-1; ++i)
        Q3w += (double)samples[i] - baseline;

    // H: samples[k2] - baseline; QoverH = Q2 / H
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

void view_waveforms(const char* filename = "/home/jinrdaq/root_data/exp/grit/t0gagg_trace_0161.root")
{
    TFile *f = TFile::Open(filename, "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Cannot open " << filename << "\n";
        return;
    }

    TTree *t = (TTree*)f->Get("tree");
    if (!t) {
        std::cerr << "Cannot get tree 'tree' from " << filename << "\n";
        f->Close(); delete f;
        return;
    }

    Int_t    length = 0;
    UShort_t samples[kMaxSamples] = {0};
    Int_t    energy = 0;
    Double_t time = 0;
    Bool_t   cv = false;
    t->SetBranchAddress("length",  &length);
    t->SetBranchAddress("samples", samples);
    if (t->GetBranch("energy")) t->SetBranchAddress("energy", &energy);
    if (t->GetBranch("time"))   t->SetBranchAddress("time",   &time);
    if (t->GetBranch("cv"))     t->SetBranchAddress("cv",     &cv);

    Long64_t n = t->GetEntries();
    if (n <= 0) {
        std::cerr << "Tree has no entries\n";
        f->Close(); delete f;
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

    std::vector<EventAnalysis> anaAll(n);

    std::cout << "Pre-computing analysis for " << n << " events ...\n";
    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        int len = length;
        if (len < 0) len = 0;
        if (len > kMaxSamples) len = kMaxSamples;

        EventAnalysis a = analyze_event(samples, len);
        anaAll[i] = a;
        if (a.valid) {
            hRise->Fill(energy, a.rise);
            hRatio->Fill(energy, a.oneMinusRatio);
            hQ2Q3->Fill(energy, a.q2q3);
            hQH->Fill(energy, a.QoverH);
        }
        if ((i + 1) % 500 == 0 || i + 1 == n) {
            std::cout << "\r  " << (i + 1) << " / " << n << std::flush;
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

    // 第二画布：上下两 pad（上 Q2/Q3，下 Q/H）
    TCanvas *c2 = new TCanvas("cQ", "Q2/Q3 and Q/H vs Energy", 900, 1000);
    c2->Divide(1, 2);

    std::vector<double> pref(kMaxSamples + 1, 0.0);

    Long64_t cur = 0;
    bool done = false;

    while (!done && cur >= 0 && cur < n) {
        t->GetEntry(cur);
        int len = length;
        if (len < 0) len = 0;
        if (len > kMaxSamples) len = kMaxSamples;

        // ---- 波形 ----
        gWave->Set(0);
        for (int k = 0; k < len; ++k)
            gWave->SetPoint(gWave->GetN(), k, samples[k]);
        gWave->SetTitle(TString::Format(
            "Event %lld / %lld  (len=%d, E=%d, t=%.3f, cv=%d);Sample index;ADC",
            (long long)cur, (long long)n, len, energy, time, (int)cv));

        // ---- 导数 ----
        pref[0] = 0.0;
        for (int m = 1; m <= len; ++m)
            pref[m] = pref[m - 1] + (double)samples[m - 1];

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

        // ---- 当前事件分析结果（已预计算） ----
        const EventAnalysis &a = anaAll[cur];
        if (a.valid) {
            std::cout << "\n  Event " << cur
                      << ": k1=" << a.k1 << ", k2=" << a.k2
                      << ", rise=" << a.rise
                      << ", baseline=" << a.baseline
                      << ", Q1=" << a.Q1 << ", Q2=" << a.Q2
                      << ", 1-Q1/Q2=" << a.oneMinusRatio
                      << ", Q2w=" << a.Q2_window
                      << ", Q3w=" << a.Q3_window
                      << ", Q2/Q3=" << a.q2q3
                      << ", H=" << a.H
                      << ", Q/H=" << a.QoverH
                      << ", E=" << energy << "\n";
            mRise->SetX(energy);  mRise->SetY(a.rise);
            mRatio->SetX(energy); mRatio->SetY(a.oneMinusRatio);
            mQ2Q3->SetX(energy);  mQ2Q3->SetY(a.q2q3);
            mQH->SetX(energy);    mQH->SetY(a.QoverH);
        } else {
            std::cout << "\n  Event " << cur << ": invalid (no D[k] >= "
                      << kDiffThreshold << " or too short)\n";
        }

        // ---- pad 1：波形 ----
        c->cd(1);
        c->GetPad(1)->SetGrid();
        gWave->Draw("AL");
        if (a.valid) {
            double ymin = gPad->GetUymin();
            double ymax = gPad->GetUymax();
            int k1w = a.k1;
            int k2w = a.k2;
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

        // ---- pad 2：导数 ----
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

        // ---- pad 3：rise vs energy ----
        c->cd(3);
        c->GetPad(3)->SetGrid();
        hRise->Draw("COLZ");
        if (a.valid) mRise->Draw("SAME");

        // ---- pad 4：1-Q1/Q2 vs energy ----
        c->cd(4);
        c->GetPad(4)->SetGrid();
        hRatio->Draw("COLZ");
        if (a.valid) mRatio->Draw("SAME");

        c->Update();

        // ---- 第二画布 pad 1：Q2/Q3 vs energy ----
        c2->cd(1);
        c2->GetPad(1)->SetGrid();
        hQ2Q3->Draw("COLZ");
        if (a.valid) mQ2Q3->Draw("SAME");

        // ---- 第二画布 pad 2：Q/H vs energy ----
        c2->cd(2);
        c2->GetPad(2)->SetGrid();
        hQH->Draw("COLZ");
        if (a.valid) mQH->Draw("SAME");

        c2->Update();

        // ---- 交互 ----
        std::cout << "\n[Event " << cur << "/" << (n - 1)
                  << "] 回车=下一个, p=上一个, q=退出, 输入数字=跳到该事件: "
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
            else std::cout << "(already at first event)\n";
        } else {
            try {
                size_t pos = 0;
                long long v = std::stoll(tok, &pos);
                if (pos == tok.size() && v >= 0 && v < n) cur = v;
                else std::cout << "Invalid event number: " << tok
                               << " (range 0.." << (n - 1) << ")\n";
            } catch (...) {
                std::cout << "Unknown command: " << tok << "\n";
            }
        }
    }

    std::cout << "\nDone.\n";
}