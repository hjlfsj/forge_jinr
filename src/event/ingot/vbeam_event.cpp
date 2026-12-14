#include "include/event/ingot/vbeam_event.h"

namespace forgerib {

void SetupInput(TTree *tree, VbeamEvent &event, const std::string &prefix) {
	tree->SetBranchAddress((prefix+"F3").c_str(),  event.f3);
	tree->SetBranchAddress((prefix+"tF3").c_str(), event.tf3);
	tree->SetBranchAddress((prefix+"F5").c_str(),  event.f5);
	tree->SetBranchAddress((prefix+"tF5").c_str(), event.tf5);
	tree->SetBranchAddress((prefix+"af3").c_str(), &event.af3);
	tree->SetBranchAddress((prefix+"af5").c_str(), &event.af5);
	tree->SetBranchAddress((prefix+"ToF").c_str(), &event.tof);
}

void SetupOutput(TTree *tree, VbeamEvent &event) {
	tree->Branch("F3",  event.f3,  "F3[4]/s");
	tree->Branch("tF3", event.tf3, "tF3[4]/s");
	tree->Branch("F5",  event.f5,  "F5[4]/s");
	tree->Branch("tF5", event.tf5, "tF5[4]/s");
	tree->Branch("af3", &event.af3, "af3/D");
	tree->Branch("af5", &event.af5, "af5/D");
	tree->Branch("ToF", &event.tof, "ToF/D");
}

void Reset(VbeamEvent &event) {
	for (int i = 0; i < 4; ++i) {
		event.f3[i]  = 0;
		event.tf3[i] = 0;
		event.f5[i]  = 0;
		event.tf5[i] = 0;
	}
	event.af3 = 0.0;
	event.af5 = 0.0;
	event.tof = 0.0;
}

}