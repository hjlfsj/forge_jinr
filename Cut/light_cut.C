{
//========= Macro generated from object: light_cut/Graph
//========= by ROOT version6.30/08
   
   TCutG *cutg = new TCutG("light_cut",10);
   cutg->SetVarX("gagg.energy");
   cutg->SetVarY("e[0]");
   cutg->SetTitle("Graph");
   cutg->SetFillStyle(1000);
   cutg->SetPoint(0,211.864,3543.49);
   cutg->SetPoint(1,487.288,453.97);
   cutg->SetPoint(2,15847.5,107.187);
   cutg->SetPoint(3,16355.9,7011.32);
   cutg->SetPoint(4,2838.98,17005);
   cutg->SetPoint(5,275.424,15744);
   cutg->SetPoint(6,190.678,10258.5);
   cutg->SetPoint(7,190.678,5529.61);
   cutg->SetPoint(8,254.237,2534.67);
   cutg->SetPoint(9,211.864,3543.49);
   cutg->Draw("");
}
