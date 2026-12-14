#ifndef __MWPC_EVENT_H__
#define __MWPC_EVENT_H__

#include <string>
#include <TTree.h>

namespace forgerib {

// MWPC 事件：
//   nx1/ny1/nx2/ny2 : 各面命中数
//   x1[32]/x2[32]   : X 面线阵（0 表示无命中）
//   y1[32]/y2[32]   : Y 面线阵（0 表示无命中）
struct MwpcEvent {
	unsigned short nx1;
	unsigned short ny1;
	unsigned short nx2;
	unsigned short ny2;
	unsigned short x1[32];
	unsigned short x2[32];
	unsigned short y1[32];
	unsigned short y2[32];
};

void SetupInput(TTree *tree, MwpcEvent &event, const std::string &prefix="");

void SetupOutput(TTree *tree, MwpcEvent &event);

void Reset(MwpcEvent &event);

}

#endif