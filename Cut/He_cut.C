{
//========= Macro generated from object: He_cut/Graph
//========= by ROOT version6.30/08
   
   cutg = new TCutG("He_cut",9);
   cutg->SetVarX("gagg.energy[0]");
   cutg->SetVarY("e[0]");
   cutg->SetTitle("Graph");
   cutg->SetFillStyle(1000);
   cutg->SetLineColor(2);
   cutg->SetLineWidth(2);
   cutg->SetPoint(0,628.258,10300.9);
   cutg->SetPoint(1,10560.5,5714.33);
   cutg->SetPoint(2,15174.7,4269.26);
   cutg->SetPoint(3,13428.1,1504.76);
   cutg->SetPoint(4,2791.97,4049.35);
   cutg->SetPoint(5,523.983,7819.12);
   cutg->SetPoint(6,523.983,10206.6);
   cutg->SetPoint(7,732.534,10300.9);
   cutg->SetPoint(8,628.258,10300.9);
   cutg->Draw("");
}
