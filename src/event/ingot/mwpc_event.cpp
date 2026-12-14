#include "include/event/ingot/mwpc_event.h"

namespace forgerib {

void SetupInput(TTree *tree, MwpcEvent &event, const std::string &prefix) {
	tree->SetBranchAddress((prefix+"nx1").c_str(), &event.nx1);
	tree->SetBranchAddress((prefix+"ny1").c_str(), &event.ny1);
	tree->SetBranchAddress((prefix+"nx2").c_str(), &event.nx2);
	tree->SetBranchAddress((prefix+"ny2").c_str(), &event.ny2);
	tree->SetBranchAddress((prefix+"x1").c_str(),  event.x1);
	tree->SetBranchAddress((prefix+"x2").c_str(),  event.x2);
	tree->SetBranchAddress((prefix+"y1").c_str(),  event.y1);
	tree->SetBranchAddress((prefix+"y2").c_str(),  event.y2);
}

void SetupOutput(TTree *tree, MwpcEvent &event) {
	tree->Branch("nx1", &event.nx1, "nx1/s");
	tree->Branch("ny1", &event.ny1, "ny1/s");
	tree->Branch("nx2", &event.nx2, "nx2/s");
	tree->Branch("ny2", &event.ny2, "ny2/s");
	tree->Branch("x1", event.x1, "x1[32]/s");
	tree->Branch("x2", event.x2, "x2[32]/s");
	tree->Branch("y1", event.y1, "y1[32]/s");
	tree->Branch("y2", event.y2, "y2[32]/s");
}

void Reset(MwpcEvent &event) {
	event.nx1 = 0;
	event.ny1 = 0;
	event.nx2 = 0;
	event.ny2 = 0;
	for (int i = 0; i < 32; ++i) {
		event.x1[i] = 0;
		event.x2[i] = 0;
		event.y1[i] = 0;
		event.y2[i] = 0;
	}
}

}