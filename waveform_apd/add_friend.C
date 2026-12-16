// draw_front_energy_2d.C
#include <TChain.h>
#include <TCanvas.h>
#include <TH2.h>
#include <iostream>

void add_friend() {
    // 1. 主树：t0d1（作为主人树）
    TChain *chain  = new TChain("tree");
    TChain *fChain = new TChain("tree");
    TChain *gChain = new TChain("tree");
    TChain *hChain = new TChain("tree");

    for (int i = 158; i < 173; i++) {
    // for (int i = 191; i < 193; i++) {
        // 第一套
        chain->Add(TString::Format("/home/jinrdaq/root_data/exp/match/t0d2_%04d.root", i));
        gChain->Add(TString::Format("/home/jinrdaq/root_data/exp/ingot/t0gagg_trace_%04d.root", i));

        // gChain->Add(TString::Format("/home/jinrdaq/root_data/exp/ingot/gagg_%04d.root", i));
    
    }
   
    chain->AddFriend(gChain, "gagg");
    


    // // 3. 检查 entry 数是否一致（应一一对应）
    // Long64_t n1 = chain->GetEntries();
    // Long64_t n2 = fChain->GetEntries();
    // std::cout << "t0d1 entries = " << n1
    //           << ", t0d2 entries = " << n2 << std::endl;
    // if (n1 != n2) {
    //     std::cerr << "WARNING: entry number mismatch!" << std::endl;
    // }

    // 4. 画二维关联图
    //    - fe 是变长数组 fe[fn]，用 fe[0] 表示数组第一个元素
    //    - 朋友树变量必须加别名前缀 d2.fe[0]
    // TCanvas *c = new TCanvas("c", "front_energy 2D", 900, 800);
    // c->SetLeftMargin(0.15);
    // c->SetRightMargin(0.15);
    // c->Divide(4,4);

    // for(Int_t i=0;i<16;i++){
    //     c->cd(i+1);
    //     chain->Draw(TString::Format("d2.e[0]:gagg.energy[0]>>hh%d(500,0,25000,500,0,50000)",i),TString::Format("gagg.index[0]==%d",i),"colz");
    //     c->Update();
    // }



    // TCanvas *c = new TCanvas("c", "front_energy 2D", 900, 800);
    // tree->Draw("e[0]:gagg.energy>>(500,0,20000,500,0,70000)","gagg.cv","colz");
    // c->Update();
        
    // TCanvas *c12 = new TCanvas("c12", "energy-strip", 900, 800);
    // c12->Divide(2,2);
    // c12->cd(1);
    // chain->Draw(TString::Format("fe[0] :fs[0]>>hd1fs(16,0,16, 999, 70, 70000)"),"","colz");
    // c12->Update();
    // c12->cd(2);
    // chain->Draw(TString::Format("be[0] :bs[0]>>hd1bs(16,0,16, 999, 70, 70000)"),"","colz");
    // c12->Update();
    // c12->cd(3);
    // chain->Draw(TString::Format("d2.fe[0] :d2.fs[0]>>hd2fs(32,0,32, 999, 70, 70000)"),"","colz");
    // c12->Update();
    // c12->cd(4);
    // chain->Draw(TString::Format("d2.be[0] :d2.bs[0]>>hd2bs(32,0,32, 999, 70, 70000)"),"","colz");
    // c12->Update();


    // TH2 *h2 = nullptr;
    
    // TCanvas *c2 = new TCanvas("c2", "front_energy 2D", 900, 800);
    // // chain->Draw("d2.fe[0]:gagg.e[8]>>h2(700,0,70000,700,0,70000)",
    // //             "", "goff");
    // chain->Draw("e[0]:d2.e[0]>>h2(600,0,60000,600,0,60000)",
    //             "", "goff");
    // h2 = (TH2*)gDirectory->Get("h2");
    // if (h2) {
    //     // h2->SetTitle("front_energy: t0d2 vs t0d1;fe[0] (t0d1);d2.fe[0] (t0d2)");
    //     h2->SetXTitle("front_energy[0] (t0d2)");
    //     h2->SetYTitle("front_energy[0] (t0d1)");
    //     h2->Draw("COLZ");
    // }

    // c2->Update();
    // c->SaveAs("front_energy_corr.png");
}
