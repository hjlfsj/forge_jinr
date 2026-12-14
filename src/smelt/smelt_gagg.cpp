#include "include/smelt/smelt_gagg.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>

#include <TFile.h>
#include <TH1F.h>
#include <TTree.h>

#include "include/event/ingot/gagg_event.h"
#include "include/event/ore/raw_csi_event.h"

namespace forgerib {

namespace {

constexpr size_t kSlotNum = 1000;
constexpr int kGaggNum = 16;

void UpdateGaggEvent(const RawCsiEvent &raw, GaggEvent &gagg) {
	if (raw.index < 0 || raw.index >= kGaggNum) return;
	Update(gagg, raw.index, raw.energy, raw.time);
}

// 对已填充的 [0, num) 按 energy 降序重排；
// energy/time/index 三者同步交换，排序后 index[k] 仍是真实晶体编号。
// 能量相同用 index 升序做 tie-breaker，保证结果确定。
void SortGaggByEnergy(GaggEvent &gagg) {
	if (gagg.num <= 1) return;
	const int n = gagg.num < GaggEvent::kMaxNum ? gagg.num : GaggEvent::kMaxNum;

	std::array<int, GaggEvent::kMaxNum> idx;
	std::iota(idx.begin(), idx.begin() + n, 0);

	std::sort(idx.begin(), idx.begin() + n,
		[&](int a, int b) {
			if (gagg.energy[a] != gagg.energy[b])
				return gagg.energy[a] > gagg.energy[b];
			return gagg.index[a] < gagg.index[b];
		});

	std::array<int,    GaggEvent::kMaxNum> e;
	std::array<double, GaggEvent::kMaxNum> t;
	std::array<int,    GaggEvent::kMaxNum> id;
	for (int k = 0; k < n; ++k) {
		e[k]  = gagg.energy[idx[k]];
		t[k]  = gagg.time[idx[k]];
		id[k] = gagg.index[idx[k]];
	}
	for (int k = 0; k < n; ++k) {
		gagg.energy[k] = e[k];
		gagg.time[k]   = t[k];
		gagg.index[k]  = id[k];
	}
}

int SmeltWithTrigger(
	const std::vector<double> &trigger_time,
	const char *path,
	const char *output_path,
	const double window,
	bool report
) {
	TFile opf(output_path, "recreate");
	TH1F forge_window("fw", "forge window", 200, -window, window);
	TTree opt("tree", "forged gagg");
	GaggEvent gagg;
	SetupOutput(&opt, gagg);

	TFile ipf(path, "read");
	TTree *ipt = (TTree*)ipf.Get("tree");
	if (!ipt) {
		std::cerr << "Error: Get tree from " << path << " failed.\n";
		return -1;
	}
	RawCsiEvent raw;
	SetupInput(ipt, raw);

	GaggEvent slots[kSlotNum];
	for (size_t i = 0; i < kSlotNum; ++i) {
		Reset(slots[i]);
	}
	size_t tofill_entry = 0;

	long long total = ipt->GetEntriesFast();
	long long last_percentage = 0;
	if (report) {
		printf("Forging gagg with trigger   0%%");
		fflush(stdout);
	}
	for (long long entry = 0; entry < total; ++entry) {
		if (report && entry * 100ll / total > last_percentage) {
			last_percentage = entry * 100ll / total;
			printf("\b\b\b\b%3lld%%", last_percentage);
			fflush(stdout);
		}
		ipt->GetEntry(entry);
		double min_time = 2*window;
		size_t min_time_entry = 0;
		for (
			auto iter = std::lower_bound(
				trigger_time.begin()+tofill_entry,
				trigger_time.end(),
				raw.time - window
			);
			iter != trigger_time.end();
			++iter
		) {
			if (*iter > raw.time + window) break;
			forge_window.Fill(raw.time - *iter);
			if (std::fabs(*iter - raw.time) < min_time) {
				min_time = std::fabs(*iter - raw.time);
				min_time_entry = iter - trigger_time.begin();
			}
		}
		if (min_time > window) continue;
		if (min_time_entry < tofill_entry) continue;
		if (min_time_entry - tofill_entry >= kSlotNum) {
			for (size_t fill = tofill_entry; fill <= min_time_entry-kSlotNum; ++fill) {
				gagg = slots[fill%kSlotNum];
				SortGaggByEnergy(gagg);
				opt.Fill();
				Reset(slots[fill%kSlotNum]);
			}
			tofill_entry = min_time_entry - kSlotNum + 1;
		}
		UpdateGaggEvent(raw, slots[min_time_entry%kSlotNum]);
	}
	for (size_t fill = tofill_entry; fill < trigger_time.size(); ++fill) {
		gagg = slots[fill%kSlotNum];
		SortGaggByEnergy(gagg);
		opt.Fill();
	}
	if (report) printf("\b\b\b\b100%%\n");

	opf.cd();
	forge_window.Write();
	opt.Write();
	ipf.Close();
	opf.Close();
	return 0;
}

int SmeltWithoutTrigger(
	const char *path,
	const char *output_path,
	const double window,
	bool report
) {
	TFile opf(output_path, "recreate");
	TH1F forge_window("fw", "forge window", 200, -window, window);
	TTree opt("tree", "forged gagg");
	GaggEvent gagg;
	SetupOutput(&opt, gagg);

	TFile ipf(path, "read");
	TTree *ipt = (TTree*)ipf.Get("tree");
	if (!ipt) {
		std::cerr << "Error: Get tree from " << path << " failed.\n";
		return -1;
	}
	RawCsiEvent raw;
	SetupInput(ipt, raw);

	Reset(gagg);
	double ref_time = -1.0;
	long long total_entries = ipt->GetEntriesFast();
	long long last_percentage = 0;
	if (report) {
		printf("Forging gagg without trigger   0%%");
		fflush(stdout);
	}
	for (long long entry = 0; entry < total_entries; ++entry) {
		if (report && entry * 100ll / total_entries > last_percentage) {
			last_percentage = entry * 100ll / total_entries;
			printf("\b\b\b\b%3lld%%", last_percentage);
			fflush(stdout);
		}
		ipt->GetEntry(entry);
		if (gagg.num == 0) {
			UpdateGaggEvent(raw, gagg);
			ref_time = raw.time;
		} else if (raw.time - ref_time < window) {
			forge_window.Fill(raw.time - ref_time);
			UpdateGaggEvent(raw, gagg);
		} else {
			SortGaggByEnergy(gagg);
			opt.Fill();
			Reset(gagg);
			UpdateGaggEvent(raw, gagg);
			ref_time = raw.time;
		}
	}
	if (gagg.num != 0) {
		SortGaggByEnergy(gagg);
		opt.Fill();
	}
	if (report) printf("\b\b\b\b100%%\n");

	opf.cd();
	forge_window.Write();
	opt.Write();
	ipf.Close();
	opf.Close();
	return 0;
}

} // namespace

int SmeltGagg(
	const std::vector<double> &trigger_time,
	const char *path,
	const char *output_path,
	const double window,
	bool report
) {
	if (trigger_time.empty()) {
		return SmeltWithoutTrigger(path, output_path, window, report);
	}
	return SmeltWithTrigger(trigger_time, path, output_path, window, report);
}

}