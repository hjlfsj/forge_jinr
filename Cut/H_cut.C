{
//========= Macro generated from object: H_cut/Graph
//========= by ROOT version6.30/08
   
   TCutG *cutg = new TCutG("H_cut",11);
   cutg->SetVarX("gagg.energy[0]");
   cutg->SetVarY("e[0]");
   cutg->SetTitle("Graph");
   cutg->SetFillStyle(1000);
   cutg->SetLineColor(2);
   cutg->SetLineWidth(2);
   cutg->SetPoint(0,732.534,5243.11);
   cutg->SetPoint(1,4486.44,2070.23);
   cutg->SetPoint(2,13245.6,656.567);
   cutg->SetPoint(3,10482.3,499.494);
   cutg->SetPoint(4,5190.3,405.25);
   cutg->SetPoint(5,888.947,625.152);
   cutg->SetPoint(6,263.295,1881.74);
   cutg->SetPoint(7,393.639,3201.16);
   cutg->SetPoint(8,419.708,5400.19);
   cutg->SetPoint(9,862.878,5117.45);
   cutg->SetPoint(10,732.534,5243.11);
   cutg->Draw("");
}
