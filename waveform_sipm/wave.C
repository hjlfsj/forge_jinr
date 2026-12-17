// draw_waveforms.C
// 用法: root -l 'draw_waveforms.C("gritt0sipm_trace_0118.root")'

#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TH1.h"
#include "TLine.h"
#include "TStyle.h"
#include <vector>
#include <iostream>

void wave(const char* filename = "/home/jinrdaq/root_data/exp/grit/t0sipm_trace_0118.root")
{
    TFile* f = TFile::Open(filename, "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "无法打开文件: " << filename << std::endl;
        return;
    }

    TTree* tree = (TTree*)f->Get("tree");
    if (!tree) {
        std::cerr << "找不到 tree" << std::endl;
        return;
    }

    // 分支: samples[5000]/s, length/I, energy/I, time/D, cv/O, out_of_range/O
    const Int_t MAXSAMP = 5000;
    Short_t samples[MAXSAMP];
    Int_t   length;
    Int_t   energy;
    Double_t time;
    Bool_t  cv;
    Bool_t  out_of_range;

    tree->SetBranchAddress("samples", &samples);
    tree->SetBranchAddress("length",  &length);
    tree->SetBranchAddress("energy",  &energy);
    tree->SetBranchAddress("time",    &time);
    tree->SetBranchAddress("cv",      &cv);
    tree->SetBranchAddress("out_of_range", &out_of_range);

    Long64_t nEntries = tree->GetEntries();
    std::cout << "总条目数: " << nEntries << std::endl;

    // 画布：每页 4x3 = 12 条波形
    const Int_t nPerPage = 12;
    const Int_t nPages = (nEntries + nPerPage - 1) / nPerPage;

    gStyle->SetOptStat(0);

    for (Int_t page = 0; page < nPages; ++page) {
        TCanvas* c = new TCanvas(Form("c_page_%d", page),
                                 Form("Waveforms page %d", page),
                                 1600, 1000);
        c->Divide(4, 3);

        for (Int_t i = 0; i < nPerPage; ++i) {
            Long64_t entry = (Long64_t)page * nPerPage + i;
            if (entry >= nEntries) break;

            tree->GetEntry(entry);

            Int_t n = length;
            if (n <= 0 || n > MAXSAMP) n = MAXSAMP;

            TPad* pad = (TPad*)c->cd(i + 1);

            // 用 TH1F 来承载波形
            TH1F* h = new TH1F(Form("h_%lld", entry),
                               Form("entry %lld  E=%d  t=%.3f  len=%d",
                                    entry, energy, time, length),
                               n, 0, n);
            h->GetXaxis()->SetTitle("sample index");
            h->GetYaxis()->SetTitle("ADC");
            h->SetLineColor(kBlue + 1);
            h->SetLineWidth(1);

            for (Int_t j = 0; j < n; ++j) {
                h->SetBinContent(j + 1, samples[j]);
            }

            h->SetMinimum(0);
            h->SetMaximum(h->GetMaximum() * 1.1 + 1);

            h->Draw("HIST");

            // 标注 out_of_range
            if (out_of_range) {
                TLine* l = new TLine(0, h->GetMaximum() * 0.9,
                                     n, h->GetMaximum() * 0.9);
                l->SetLineColor(kRed);
                l->SetLineStyle(2);
                l->Draw();
            }
        }

        c->Update();
        c->Draw();
        // c->Print(Form("waveforms_page_%d.png", page));
        // c->Print(Form("waveforms_page_%d.pdf", page));
        std::cout << "已输出 page " << page << std::endl;
    }

    std::cout << "完成，共 " << nPages << " 页。" << std::endl;
}