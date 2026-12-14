{
//========= Macro generated from object: Li_cut/Graph
//========= by ROOT version6.30/08
   
   cutg = new TCutG("Li_cut",8);
   cutg->SetVarX("gagg.energy[0]");
   cutg->SetVarY("e[0]");
   cutg->SetTitle("Graph");
   cutg->SetFillStyle(1000);
   cutg->SetLineColor(2);
   cutg->SetLineWidth(2);
   cutg->SetPoint(0,628.258,15075.9);
   cutg->SetPoint(1,7197.6,8101.85);
   cutg->SetPoint(2,15174.7,5494.43);
   cutg->SetPoint(3,16217.4,6970.92);
   cutg->SetPoint(4,4460.38,14918.8);
   cutg->SetPoint(5,1358.19,17212.1);
   cutg->SetPoint(6,602.19,14981.7);
   cutg->SetPoint(7,628.258,15075.9);
   cutg->Draw("");
}
