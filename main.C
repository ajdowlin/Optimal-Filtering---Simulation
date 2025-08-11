#include <algorithm>
#include <stdexcept>
#include <string>
#include "./globals.h"
//#include "./getOFWeights.C"
#include "TChain.h"
#include "TCut.h"
#include "TEntryList.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TSystem.h"
#include "TDirectory.h"
#include <vector>
#include <iostream>

int main() {
  setup();  // defines/loads: chain_data, fitFile, etc.

  auto params = ExtractFitParams(fitFile, false);

  // Energy bins
  double energies[] = {0,20,40,60,80,100};
  const int nE = sizeof(energies)/sizeof(energies[0]);

  // ModID lookup
  std::vector<Long64_t> modxs, modys;
  LoadCSV("../Pb_ModID.csv", modxs, modys);

  // Begin loop over energies
  for (int i = 0; i < nE - 1; ++i) {
    TCut eCut = Form("flux_eTot > %g && flux_eTot < %g",energies[i], energies[i+1]);
    // Build a TEntryList for this cut 
    TString elName = Form("elist_%d", i);
    chain_data->Draw(Form(">>%s", elName.Data()), eCut, "entrylist");
    auto elist = dynamic_cast<TEntryList*>(gDirectory->Get(elName));
    if (!elist || elist->GetN() == 0) {
      std::cout << "[bin " << i << "] no entries for cut " << eCut.GetTitle() << "\n";
      if (elist) { delete elist; gDirectory->Delete(Form("%s;*", elName.Data())); }
      continue;
    }

    // Set up a TTreeReader over only those entries
    chain_data->SetEntryList(elist);
    TTreeReader reader(chain_data);

    TTreeReaderValue<Double_t>  eTot(reader, "flux_eTot");
    TTreeReaderValue<Long64_t>  modx(reader, "flux_modx");
    TTreeReaderValue<Long64_t>  mody(reader, "flux_mody");
    TTreeReaderValue<Double_t>  truet(reader, "flux_timing");
    TTreeReaderArray<Float_t>   volts(reader, "pulse_front");

    // Loop
    while (reader.Next()) {
      if (!CheckSimID(*modx, *mody, modxs, modys)) continue;
      auto it = std::min_element(volts.begin(), volts.end()); 
      float vmin = (it != volts.end()) ? *it : std::numeric_limits<float>::quiet_NaN();
      int   imin = (it != volts.end()) ? static_cast<int>(std::distance(volts.begin(), it)) : -1;

      

    }

   
    delete elist;
    gDirectory->Delete(Form("%s;*", elName.Data()));

    return 1;
  }
}
