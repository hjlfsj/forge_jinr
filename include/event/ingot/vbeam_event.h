#ifndef __VBEAM_EVENT_H__
#define __VBEAM_EVENT_H__

#include <string>
#include <TTree.h>

namespace forgerib {

// VBEAM 事件：
//   F3[4]/tF3[4] : F3 四重 ADC 与时间
//   F5[4]/tF5[4] : F5 四重 ADC 与时间
//   af3/af5      : F3/F5 的幅度（F3/F5 四重完整时才有效）
//   tof          : 飞行时间（F3/F5 四重均完整时才有效）
struct VbeamEvent {
	unsigned short f3[4];
	unsigned short tf3[4];
	unsigned short f5[4];
	unsigned short tf5[4];
	double af3;
	double af5;
	double tof;
};

void SetupInput(TTree *tree, VbeamEvent &event, const std::string &prefix="");

void SetupOutput(TTree *tree, VbeamEvent &event);

void Reset(VbeamEvent &event);

}

#endif