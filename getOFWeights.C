#ifndef GET_Weights
#define GET_Weights
#include "./globals.h"

//Return structure of weights
struct weights {
  std::vector<double> a;
  std::vector<double> b;
};

weights getWeights(std::vector<float> times,
		   std::vector<float>& errs,
		   double params[2],
		   bool v = false)
{
  /*
    Function that returns tap weights a_i and b_i
    Takes:
         times: times (ns) relative to maximum sample point
	 errs: Autocorrellation matrix diagonal elements
	 params: Mod moyal fall width and rise width
	 v: verbose? 
  */

  weights output;
  const std::size_t n = times.size();
  const Int_t nInt    = static_cast<Int_t>(n);
  if (times.empty()){throw std::runtime_error("getWeights(): the 'times' vector is empty.");}

  auto [minIt, maxIt] = std::minmax_element(times.begin(), times.end());
  const double xmin = *minIt;// lowest time stamp in the data
  const double xmax = *maxIt;// highest time stamp in data

  TF1 *fnorm = new TF1("fMoyal","[0]*exp(-((x-[1])/(2*[2]))-0.5*exp(-(x-[1])/[3]))",-20, 40); //long range moyal for normalizing
  fnorm->SetParameter(0,1);
  fnorm->SetParameter(1,0);
  fnorm->SetParameter(2, params[0]);
  fnorm->SetParameter(3, params[1]);
  fnorm->SetParameter(0, 1/fnorm->GetMaximum()); // normalize waveform 
  fnorm->SetParameter(1, -fnorm->GetMaximumX()); // align waveform with max location

  TMatrixD matrix(n+2, n+2);
  matrix.Zero();
  std::vector<double> f_vals(n); //function vals
  std::vector<double> df_vals(n); //derivative vals
  std::vector<double> scan_vals(n); //autocorrelation diagonal values
  for (int i = 0; i < n; ++i) {
    f_vals[i] = fnorm->Eval(times[i]);
    df_vals[i] = fnorm->Derivative(times[i]);
    scan_vals[i] =  errs[i];
  }
  double prod = std::accumulate(scan_vals.begin(),scan_vals.end(),1.0,std::multiplies<double>());
  for (auto& x : scan_vals) {
    x /= prod;
  }
  //Autocorrelation vals along the upper right nxn diagonal
  for (int i = 0; i < n; ++i) {
      matrix(i, i) = scan_vals[i];
    }
  // Fill the (n+1)th column and row with function values
  for (int i = 0; i < n; ++i) {
    matrix(i, n) = f_vals[i];
    matrix(n, i) = f_vals[i];
  }
  // Fill the (n+2)th column and row with derivative values
  for (int i = 0; i < n; ++i) {
    matrix(i, n+1) = df_vals[i];
    matrix(n+1, i) = df_vals[i];
  }
  if(v){
    cout<<"Created Matrix, starting inversion"<<endl;
  }
  matrix.Invert();
  TVectorD veca_in(n+2);
  TVectorD vecb_in(n+2);
  veca_in.Zero();
  vecb_in.Zero();
  veca_in[n] = 1;
  vecb_in[n+1] = 1;
  output.a = matrix * veca_in;
  output.b = matrix * vecb_in;
   
  if(v){
    TF1* fnormCopy = (TF1*)fnorm->Clone("fMoyalCopy"); //create copy for shifting showing sliced waveform
    fnormCopy->SetRange(xmin, xmax); 
    fnorm->SetLineColor(kBlue);
    fnorm->SetLineWidth(1);        // original with normal linewidth
    fnormCopy->SetLineColor(kRed);
    fnormCopy->SetLineWidth(3);
    fnormCopy->SetRange(xmin, xmax);
    TCanvas* c6 = new TCanvas("Shape", "Normalized Waveform for OF Weights", 900, 600);
    c6->cd();
    fnorm->Draw();
    fnormCopy->Draw("same");  
    auto legend = new TLegend(0.65, 0.75, 0.89, 0.89);
    legend->AddEntry(fnorm,     "Full Waveform",     "l");
    legend->AddEntry(fnormCopy, "Used To Create Weights",  "l");
    legend->Draw();
    cout<<"Created normalized function using input params."<<endl;
    c6->SaveAs("fit.png");

    TGraph *ga = new TGraph(times.size(),times.data(), a_vals.data());
    TGraph *gb = new TGraph(times.size(),times.data(), b_vals.data());
    TCanvas* cab = new TCanvas("cab", "weights",1200,500);
    cab->Divide(2,1);
    cab->cd(1);
    ga->SetMarkerSize(2.0);
    gb->SetMarkerSize(2.0);
    ga->SetTitle("Weights for measurement of A;Time [ns];Weight a");
    gb->SetTitle("Weights for measurement of A*#tau;Time [ns];Weight b");
    ga->Draw("AP");
    cab->cd(2);
    gb->Draw("AP");
    cout<<"finished creating weights"<<endl;
  }
  return output;
}
#endif
