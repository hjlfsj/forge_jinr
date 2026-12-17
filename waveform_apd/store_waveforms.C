// store_waveforms.C
// 用法：
//   root -l 'store_waveforms.C("/home/jinrdaq/root_data/exp", 158, 173, "/home/jinrdaq/root_data/exp/PSD")'
//
// 功能：
//   1) 读 match/t0d2_%04d.root (tree) + ingot/t0gagg_trace_%04d.root (gagg, friend)
//   2) 筛选 d2.num==1 && gagg.valid && gagg.length>0 && gagg.length<=kMaxSamples （不使用 cut）
//   3) 手动新建树 + 手动 Branch，逐 entry 读旧 samples[i] 填入新分支，分别存入：
//        <outDir>/out_d2.root    (树名 tree，分支与 t0d2 一致)
//        <outDir>/out_gagg.root  (树名 tree，分支与 t0gagg_trace 一致)
//
// 说明：
//   - 不使用 CloneTree/CopyTree/CopyAddresses/SetEntryList，避免 TLeafS::FillBasket 的
//     fMaximum 截断问题导致 samples 变长数组写坏。
//   - 手动 Branch 声明所有分支，samples 用 samples[length]/s 显式声明变长数组。
//   - 逐 entry 读旧 samples[i] 到临时数组，再 Fill 新树。

#include <iostream>
#include <string>
#include <vector>
#include <cctype>
#include <algorithm>

#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TString.h"
#include "TROOT.h"
#include "TSystem.h"

constexpr int kMaxSamples = 5000;
constexpr int kMaxMul     = 1024;

void store_waveforms(const char* baseDir = "/home/jinrdaq/root_data/exp",
                     int runLo = 323, int runHi = 325,
                     const char* outDir = "/home/jinrdaq/root_data/exp/PSD")
{
    gSystem->mkdir(outDir, kTRUE);
    TString outD2   = TString::Format("%s/out%04d_%04d_d2.root",   outDir, runLo, runHi-1);
    TString outGagg = TString::Format("%s/out%04d_%04d_gagg.root", outDir, runLo, runHi-1);

    TChain *chain  = new TChain("tree");
    TChain *gChain = new TChain("tree");

    for (int i = runLo; i < runHi; ++i) {
        TString f1 = TString::Format("%s/match/t0d2_%04d.root", baseDir, i);
        TString f2 = TString::Format("%s/ingot/t0gagg_trace_%04d.root", baseDir, i);
        if (!gSystem->AccessPathName(f1)) chain->Add(f1);
        else std::cerr << "MISSING: " << f1 << "\n";
        if (!gSystem->AccessPathName(f2)) gChain->Add(f2);
        else std::cerr << "MISSING: " << f2 << "\n";
    }
    chain->AddFriend(gChain, "gagg");

    Long64_t nAll = chain->GetEntries();
    if (nAll <= 0) { std::cerr << "Chain has no entries\n"; return; }
    std::cout << "Chain entries: " << nAll << "\n";

    // ---- 原树缓冲区 ----
    Int_t    num = 0;
    Double_t d2_fs[kMaxMul] = {0}, d2_bs[kMaxMul] = {0};
    Double_t d2_e [kMaxMul] = {0}, d2_t [kMaxMul] = {0};
    Double_t d2_x [kMaxMul] = {0}, d2_y [kMaxMul] = {0}, d2_z[kMaxMul] = {0};
    Int_t    d2_mt[kMaxMul] = {0};
    Double_t d2_ed[kMaxMul] = {0};

    chain->SetBranchAddress("num",         &num);
    if (chain->GetBranch("front_strip")) chain->SetBranchAddress("front_strip", d2_fs);
    if (chain->GetBranch("back_strip"))  chain->SetBranchAddress("back_strip",  d2_bs);
    if (chain->GetBranch("energy"))      chain->SetBranchAddress("energy",      d2_e);
    if (chain->GetBranch("time"))        chain->SetBranchAddress("time",        d2_t);
    if (chain->GetBranch("x"))           chain->SetBranchAddress("x",           d2_x);
    if (chain->GetBranch("y"))           chain->SetBranchAddress("y",           d2_y);
    if (chain->GetBranch("z"))           chain->SetBranchAddress("z",           d2_z);
    if (chain->GetBranch("merge_tag"))   chain->SetBranchAddress("merge_tag",   d2_mt);
    if (chain->GetBranch("energy_diff")) chain->SetBranchAddress("energy_diff", d2_ed);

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

    // ---- 第一步：收集通过筛选的 entry ----
    std::cout << "Scanning " << nAll << " entries ...\n";
    std::vector<Long64_t> goodEntries;
    goodEntries.reserve(200000);
    Long64_t nSkipLen = 0;

    for (Long64_t i = 0; i < nAll; ++i) {
        Long64_t got = chain->GetEntry(i);
        if ((i + 1) % 1000000 == 0 || i + 1 == nAll) {
            std::cout << "  scanned " << (i + 1) << " / " << nAll
                      << "  pass=" << goodEntries.size()
                      << "  skipLen=" << nSkipLen
                      << "  got=" << got << "\n";
            std::cout.flush();
        }
        if (got <= 0)      continue;
        if (num != 1)      continue;
        if (!g_valid)      continue;
        if (g_length <= 0) continue;

        if (!(d2_fs[0]>=0 && d2_fs[0]<=10 && d2_bs[0]>=5 && d2_bs[0] <=16))  continue;

        if (g_length > kMaxSamples) {
            ++nSkipLen;
            if (nSkipLen <= 20) {
                std::cerr << "\nWARNING: g_length=" << g_length
                          << " > kMaxSamples=" << kMaxSamples
                          << " at entry " << i << ", skipping\n";
            }
            continue;
        }
        goodEntries.push_back(i);
    }

    std::cout << "\nScan done. Pass: " << goodEntries.size()
              << ", skipLen: " << nSkipLen << "\n";
    if (goodEntries.empty()) { std::cerr << "No events pass\n"; return; }

    // ---- 第二步：建输出文件 + 手动建树 ----
    TFile *fOutD2   = new TFile(outD2,   "RECREATE");
    TFile *fOutGagg = new TFile(outGagg, "RECREATE");
    if (!fOutD2 || fOutD2->IsZombie() || !fOutGagg || fOutGagg->IsZombie()) {
        std::cerr << "Cannot create output files\n";
        return;
    }

    // ===== 主树 =====
    fOutD2->cd();
    TTree *tOutD2 = new TTree("tree", "matched dssd (no cut)");

    Int_t    o_num = 0;
    Double_t o_fs[kMaxMul] = {0}, o_bs[kMaxMul] = {0};
    Double_t o_e [kMaxMul] = {0}, o_t [kMaxMul] = {0};
    Double_t o_x [kMaxMul] = {0}, o_y [kMaxMul] = {0}, o_z[kMaxMul] = {0};
    Int_t    o_mt[kMaxMul] = {0};
    Double_t o_ed[kMaxMul] = {0};

    tOutD2->Branch("num",         &o_num, "num/I");
    tOutD2->Branch("front_strip", o_fs,   "front_strip[num]/D");
    tOutD2->Branch("back_strip",  o_bs,   "back_strip[num]/D");
    tOutD2->Branch("energy",      o_e,    "energy[num]/D");
    tOutD2->Branch("time",        o_t,    "time[num]/D");
    tOutD2->Branch("x",           o_x,    "x[num]/D");
    tOutD2->Branch("y",           o_y,    "y[num]/D");
    tOutD2->Branch("z",           o_z,    "z[num]/D");
    tOutD2->Branch("merge_tag",   o_mt,   "merge_tag[num]/I");
    tOutD2->Branch("energy_diff", o_ed,   "energy_diff[num]/D");

    // ===== friend 树 =====
    fOutGagg->cd();
    TTree *tOutGagg = new TTree("tree", "forged t0s (no cut)");

    Bool_t   o_valid  = false;
    Double_t o_gtime  = 0;
    Int_t    o_gen    = 0;
    Int_t    o_glen   = 0;
    UShort_t o_gsamp[kMaxSamples] = {0};
    Bool_t   o_oor    = false;

    tOutGagg->Branch("valid",        &o_valid, "valid/O");
    tOutGagg->Branch("time",         &o_gtime, "time/D");
    tOutGagg->Branch("energy",       &o_gen,   "energy/I");
    tOutGagg->Branch("length",       &o_glen,  "length/I");
    tOutGagg->Branch("samples",      o_gsamp,  "samples[length]/s");
    tOutGagg->Branch("out_of_range", &o_oor,   "out_of_range/O");

    // ---- 第三步：逐 entry 读取 + 填入 ----
    for (size_t j = 0; j < goodEntries.size(); ++j) {
        Long64_t e = goodEntries[j];
        chain->GetEntry(e);

        // 主树：逐个标量/数组复制
        o_num = num;
        for (int m = 0; m < num && m < kMaxMul; ++m) {
            o_fs[m] = d2_fs[m];
            o_bs[m] = d2_bs[m];
            o_e [m] = d2_e [m];
            o_t [m] = d2_t [m];
            o_x [m] = d2_x [m];
            o_y [m] = d2_y [m];
            o_z [m] = d2_z [m];
            o_mt[m] = d2_mt[m];
            o_ed[m] = d2_ed[m];
        }
        fOutD2->cd();
        tOutD2->Fill();

        // friend 树：逐个 sample 复制
        o_valid = g_valid;
        o_gtime = g_time;
        o_gen   = g_energy;
        int lenCopy = g_length;
        if (lenCopy < 0) lenCopy = 0;
        if (lenCopy > kMaxSamples) lenCopy = kMaxSamples;
        o_glen = lenCopy;
        for (int m = 0; m < lenCopy; ++m) o_gsamp[m] = g_samples[m];
        o_oor = g_oor;

        fOutGagg->cd();
        tOutGagg->Fill();

        if ((j + 1) % 50000 == 0 || j + 1 == goodEntries.size()) {
            std::cout << "  filled " << (j + 1) << " / " << goodEntries.size() << "\n";
            std::cout.flush();
        }
    }

    // ---- 写树并关闭 ----
    fOutD2->cd();
    tOutD2->Write("", TObject::kOverwrite);
    std::cout << "out_d2 entries   = " << tOutD2->GetEntries() << "\n";

    fOutGagg->cd();
    tOutGagg->Write("", TObject::kOverwrite);
    std::cout << "out_gagg entries = " << tOutGagg->GetEntries() << "\n";

    fOutD2->Close();
    fOutGagg->Close();

    std::cout << "Done. Output:\n  " << outD2 << "\n  " << outGagg << "\n";
}