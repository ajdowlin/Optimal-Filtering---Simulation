#ifndef OF_SETUP
#define OF_SETUP

#include "TChain.h"
#include "TTree.h"
#include "TCut.h"
#include "TMath.h"
#include "TCanvas.h"
#include "RooRealVar.h"
#include "RooArgSet.h"
#include "RooDataSet.h"
#include "RooFormulaVar.h"
#include "RooWorkspace.h"
#include "RooFit.h"
#include "TH1.h"
#include "TAxis.h"
#include "TROOT.h"
#include "Math/Integrator.h"
#include "Math/IntegratorOptions.h"
#include "Math/Functor.h"

TChain* chain_data = new TChain();

bool savePlots = true;
bool test = true;
int maxFiles = 50; //sets to 2 if test is true
TString fitFile = "../fitOut.root";
TString plotDir = "./plots";
std::vector<float> *time_ = nullptr;
Long64_t modx, mody;
Double_t truet;
Double_t energy;


void LoadFluxAndPulses(TChain* chain_data, int maxFiles) {
    std::vector<TString> badFiles;

    for (int i = 1; i <= maxFiles; ++i) {
      if(i==25){continue;}
        TString filename = Form("../data/flux_and_pulses_%i.root", i);
        // Try opening
        TFile* f = TFile::Open(filename, "READ");
        if (!f || f->IsZombie()) {
            std::cerr << "[Error] Cannot open or file is corrupted: "
                      << filename << "\n";
            badFiles.push_back(filename);
            delete f;
            continue;
        }
        // Check the tree/key exists
        if (!f->GetListOfKeys()->Contains("flux_pulses")) {
            std::cerr << "[Error] Missing TTree \"flux_pulses\" in: "
                      << filename << "\n";
            badFiles.push_back(filename);
            f->Close();
            delete f;
            continue;
        }
        // Good to go
        chain_data->Add(filename + "/flux_pulses");
        f->Close();
        delete f;
    }
}


void setup(){
  chain_data->Reset();
  if(test){maxFiles = 2;}
  LoadFluxAndPulses(chain_data, maxFiles);

  int n = 1024;
  time_ = new std::vector<float>(n);
  for(int i = 0; i < n; ++i){    (*time_)[i] = i * 0.2f;}

}

//Prepend a point to a TGraph, used to set boundary points in CFD threshold scan
void PrependPoint(TGraph* gr, double xnew, double ynew) {
    const int n = gr->GetN();
    for (int i = n - 1; i >= 0; --i) {
        double x, y;
        gr->GetPoint(i, x, y);
        gr->SetPoint(i + 1, x, y);
    }
    gr->SetPoint(0, xnew, ynew);
}
//Load CSV containing Pb Module IDs
void LoadCSV(const std::string& filename,
             std::vector<Long64_t>& modx,
             std::vector<Long64_t>& mody)
{
    std::ifstream in(filename);
    if (!in.is_open())
        throw std::runtime_error("Could not open file " + filename);

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        int xi, yi;
        char comma;
        // parse “xi,yi”
        if (!(ss >> xi >> comma >> yi)) {
            // malformed line? skip
            continue;
        }
        modx.push_back(xi);
        mody.push_back(yi);
    }
}
//Check a given ID against Pb Module IDs
bool CheckSimID(Long64_t x,
                Long64_t y,
                const std::vector<Long64_t>& modxs,
                const std::vector<Long64_t>& modys)
{
    if (modxs.size() != modys.size()) {
        std::cerr << "Data size mismatch: "
                  << modxs.size() << " vs " << modys.size() << "\n";
        return false;
    }

    for (size_t i = 0; i < modxs.size(); ++i) {
        if (modxs[i] == x && modys[i] == y) {
            return true;
        }
    }
    return false;
}

//Function that returns indices of an array from n indexes before the zero point, to some m indexes after 0 point
//Allowable to have negative values of n, m such that the returned indices do not contain the index of the 0 point
std::vector<size_t> getSliceIndicesAroundZero(
    const std::vector<float>& time_shifted,
    int n,
    int m
) {
    auto it_zero = std::find(time_shifted.begin(), time_shifted.end(), 0.0f);
    if (it_zero == time_shifted.end()) {
        throw std::runtime_error("getSliceIndicesAroundZero(): did not find a 0.0f entry.");
    }
    int idx0 = static_cast<int>(std::distance(time_shifted.begin(), it_zero));
    int  N   = static_cast<int>(time_shifted.size());

    int start = idx0 - n;
    int   end = idx0 + m;

    if (start < 0 || end >= N) {
        throw std::runtime_error(
            "getSliceIndicesAroundZero(): computed [start,end] = [" +
            std::to_string(start) + ", " + std::to_string(end) +
            "] is out of range (size=" + std::to_string(N) + ")."
        );
    }
    if (start > end) {
        return {};
    }

    std::vector<size_t> idxs;
    idxs.reserve(end - start + 1);
    for (int i = start; i <= end; ++i) {
        idxs.push_back(static_cast<size_t>(i));
    }
    return idxs;
}


template<typename T, std::size_t N, std::size_t M>
std::array<T, M> selectByIndices(const T (&data)[N],
                                 const std::size_t (&indices)[M]) {
    std::array<T, M> result;
    for (std::size_t i = 0; i < M; ++i) {
        // optional bounds‐check; you can remove the if if you trust indices
        if (indices[i] < N) {
            result[i] = data[indices[i]];
        } else {
            throw std::out_of_range("Index out of range in selectByIndices");
        }
    }
    return result;
}

std::vector<double> ExtractFitParams(TString fitFile, bool showPlots){

  std::unique_ptr<TFile> fIn(TFile::Open(fitFile, "READ"));
  if (!fIn || fIn->IsZombie()) {
    std::cerr << "Cannot open input file " << fitFile << std::endl;
    return {0.0, 0.0};
  }

  auto tr = dynamic_cast<TTree*>(fIn->Get("FitResults"));
  if (!tr) {
    std::cerr << "Tree FitResults not found in " << fitFile << std::endl;
    return {0.0, 0.0};
  }
  struct HistInfo { const char* expr; const char* title; int n; double lo, hi; };
  const HistInfo hSpec[] = {
    {"Mean",       "Mean;Pulse maximum [ns];Entries",     100,  55, 125},
    {"Const1",     "Const;Const;Entries",                 100,   0, 10},
    {"FallWidth1", "FallWidth1;#sigma_{fall} [ns];Entries",100,   0,  2},
    {"RiseWidth1", "RiseWidth1;#sigma_{rise} [ns];Entries",100,   0,  2}
  };
  constexpr int nH = sizeof(hSpec)/sizeof(HistInfo);

  std::vector<std::unique_ptr<TH1D>> hists;
  hists.reserve(nH);
  for (int i = 0; i < nH; ++i) {
    const auto& s = hSpec[i];
    auto h = std::make_unique<TH1D>(Form("h_%s", s.expr),
				    s.title,
				    s.n, s.lo, s.hi);
    tr->Draw(Form("%s>>h_%s", s.expr, s.expr), "", "GOFF");
    h->SetDirectory(nullptr);
    hists.push_back(std::move(h));
  }

  std::vector<double> params(2, 0.0);
  gStyle->SetOptFit(showPlots);
  for (size_t i = 0; i < hists.size(); ++i) {
    TH1D* h = hists[i].get();
    
    // Fit with a Gaussian
    auto g = new TF1("g", "gaus",
		     h->GetXaxis()->GetXmin(),
		     h->GetXaxis()->GetXmax());
    h->Fit(g, "Q");

    double mu    = g->GetParameter(1);
    double muErr = g->GetParError(1);
    std::cout << h->GetName()
	      << " :  μ = " << mu
	      << "  ±  " << muErr << "\n";
    
    // Store only the last two fits (i=2,3 → params[0,1])
    if (i >= 2) {
      params[i - 2] = mu;
    }

    // Optionally draw & save
    if (showPlots) {
      TCanvas c(Form("c_%s", h->GetName()),
		h->GetTitle(), 800, 600);
      h->Draw("E");
      g->Draw("same");
      if (!plotDir.IsNull()) {
                gSystem->Exec(Form("mkdir -p %s", plotDir.Data()));
                c.SaveAs(Form("%s/%s.png",
                              plotDir.Data(),
                              h->GetName()));
      }
    }
    
    delete g;
  }
  
  return params;
}

#endif
