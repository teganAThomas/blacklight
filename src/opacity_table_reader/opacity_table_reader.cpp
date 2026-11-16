// Blacklight opacity table reader

// C++ headers
#include <algorithm>  // remove
#include <cctype>     // tolower
#include <cmath>      // abs, pow
#include <cstdint>    // int32_t
#include <cstdio>     // snprintf, fopen, fgetc, fgets, ungetc
#include <cstdlib>    // atof
#include <cstring>    // strncmp, strtok
#include <fstream>    // ifstream
#include <ios>        // ios_base, streamoff
#include <iosfwd>     // streampos
#include <optional>   // optional
#include <sstream>    // ostringstream
#include <string>     // getline, stod, stoi, string

// Library headers
#include <omp.h>  // pragmas, omp_get_wtime

// Blacklight headers
#include "opacity_table_reader.hpp"
#include "../blacklight.hpp"                 // Math, enums
#include "../input_reader/input_reader.hpp"  // InputReader
#include "../utils/array.hpp"                // Array
#include "../utils/exceptions.hpp"           // BlacklightException, BlacklightWarning
#include "../utils/file_io.hpp"              // ReadBinary

//--------------------------------------------------------------------------------------------------

// Simulation reader constructor
// Inputs:
//   p_input_reader_: pointer to object containing input parameters
// Notes:
//   File is not opened for writing until Read() function is called because the file name might be
//       reformatted after this constructor is called.
OpacityTableReader::OpacityTableReader(const InputReader *p_input_reader_)
  : p_input_reader(p_input_reader_)
{
  // Copy general input data
  model_type = p_input_reader->model_type.value();
  opacity_table = p_input_reader->opacity_table.value();
  if(opacity_table){
    opacity_file = p_input_reader->opacity_file.value();
    ne_ni = p_input_reader->plasma_ne_ni.value();
    mu = p_input_reader->plasma_mu.value();
    nfree_file = p_input_reader->opacity_nfree_file.value_or("");
    if (nfree_file == "none")
      nfree_file = "";
  }

}

//--------------------------------------------------------------------------------------------------

// Simulation reader destructor
OpacityTableReader::~OpacityTableReader()
{
  if (num_freqs > 0){
    freq_grid.Deallocate();
  }
  if (num_temps > 0){
    temp_grid.Deallocate();
  }
  if (num_rho > 0){
    rho_grid.Deallocate();
  }
  if (num_freqs > 0 && num_temps > 0 && num_rho > 0){
    ross_tab.Deallocate();
    plan_tab.Deallocate();
  }
  nfree_tab.Deallocate();
}

//--------------------------------------------------------------------------------------------------

// Opacity table reader read and initialize function
// Inputs:
//   snapshot: index (starting at 0) of which snapshot is about to be prepared
// Outputs:
//   returned value: execution time in seconds
// Notes:
//   Reads opacity table from file specified in input file.
//   This function is largely adapted from code written by Shane Davis
//   specifically the function MonteCarlo::InitUserMonteCarloData() in athena/src/pgen/mc_tde.cpp
double OpacityTableReader::Read(int snapshot)
{

  // Only proceed if needed
  if (model_type != ModelType::simulation)
    return 0.0;
  if(!opacity_table)
    return 0.0;

  std::cout << "Reading opacity table from file..." << opacity_file << std::endl;
  double time_start = omp_get_wtime();

  int num_read = 1;

  // Read new files

  // Determine file name
  std::string opacity_file_formatted = opacity_file;
  //std::cout << "Formatted opacity file name: " << opacity_file_formatted << std::endl;

  // Open input file
  if ( (opac_file=fopen(opacity_file_formatted.c_str(),"r"))==NULL) {
    std::stringstream msg;
    msg << "FATAL ERROR: Could not open " << opacity_file_formatted << "." << std::endl;
    throw BlacklightException(msg.str().c_str());
  }
  // Read basic data about file
  fscanf(opac_file,"%d",&(num_freqs));
  fscanf(opac_file,"%d",&(num_temps));
  fscanf(opac_file,"%d",&(num_rho));
  
  // allocate arrays
  freq_grid.Allocate(num_freqs);
  temp_grid.Allocate(num_temps);
  rho_grid.Allocate(num_rho);
  ross_tab.Allocate(num_freqs,num_temps,num_rho);
  plan_tab.Allocate(num_freqs,num_temps,num_rho);

  for(int i=0; i<num_freqs; ++i){
    fscanf(opac_file,"%lf",&(freq_grid(i)));
  }

  // convert to erg
  double keverg = 1.602176634e-9;
  for(int i=0; i<num_freqs; ++i)
    freq_grid(i) *= keverg;
  // Group k covers [E_k, E_{k+1}) and its tabulated value is the mean over that group ("mean"
  // reading). The lower bounds are uniform in log E, and the top group's upper edge continues
  // that spacing, so the table covers [E_0, E_{N-1} + dlf].
  fmin = std::log10(freq_grid(0));
  dlf = (std::log10(freq_grid(num_freqs-1)) - fmin) / (num_freqs-1);
  fmax = std::log10(freq_grid(num_freqs-1)) + dlf;

  // temperature grid (keV)
  for(int i=0; i<num_temps; ++i){
    fscanf(opac_file,"%lf",&(temp_grid(i)));
  }

  // convert to kelvin
  for(int i=0; i<num_temps; ++i)
    temp_grid(i) *= keverg/Physics::k_b;
  tmin = std::log10(temp_grid(0));
  tmax = std::log10(temp_grid(num_temps-1));
  dlt = (tmax-tmin)/(num_temps-1);
  // note temperature grid not uniform in log

  // density grid (g/cm^3)
  for(int i=0; i<num_rho; ++i) {
    fscanf(opac_file,"%lf",&(rho_grid(i)));
  }
  rmin = std::log10(rho_grid(0));
  rmax = std::log10(rho_grid(num_rho-1));
  dlr = (rmax-rmin)/(num_rho-1);


  std::cout<<"Opacity table frequency range from "<<freq_grid(0)/Physics::h<<" to "<<std::pow(10.0,fmax)/Physics::h<< " Hz (group upper edge) with "<<num_freqs<<" groups in total."<<std::endl;
  std::cout<<"Opacity table temperature range from "<<temp_grid(0)<<" to "<<temp_grid(num_temps-1)<<" K with "<<num_temps<<" temperatures in total."<<std::endl;
  std::cout<<"Opacity table density range from "<<rho_grid(0)<<" to "<<rho_grid(num_rho-1)<<" g/cm^3 with "<<num_rho<<" densities in total."<<std::endl;


  // frequency integrated rosseland mean
  // Read in but not used
  double buf;
  for(int j=0; j<num_temps; ++j) {
    for(int i=0; i<num_rho; ++i) {
      fscanf(opac_file,"%lf",&buf);
    }
  }

  // frequency integrated planck mean
  // Read in but not used
  for(int j=0; j<num_temps; ++j) {
    for(int i=0; i<num_rho; ++i) {
      fscanf(opac_file,"%lf",&buf);
    }
  }

  // ross mean for each frequency group
  for(int k=0; k<num_freqs; ++k) {
    for(int j=0; j<num_temps; ++j) {
      for(int i=0; i<num_rho; ++i) {
        fscanf(opac_file,"%lf",&(ross_tab(k,j,i)));
        ross_tab(k,j,i) *= rho_grid(i);
      }
    }
  }

  // planck mean for each frequency group
  for(int k=0; k<num_freqs; ++k) {
    for(int j=0; j<num_temps; ++j) {
      for(int i=0; i<num_rho; ++i) {
        fscanf(opac_file,"%lf",&(plan_tab(k,j,i)));
        plan_tab(k,j,i) *= rho_grid(i);
      }
    }
  }

  // ross absorption only for each frequency group
  for(int k=0; k<num_freqs; ++k) {
    for(int j=0; j<num_temps; ++j) {
      for(int i=0; i<num_rho; ++i) {
        fscanf(opac_file,"%lf",&(ross_tab(k,j,i)));
        ross_tab(k,j,i) *= rho_grid(i);
      }
    }
  }
  // Free electrons per atom, checked against the table's (T, rho) grid before it is resampled
  if (!nfree_file.empty())
    ReadNFree();

  //std::ofstream kTFile;
  //kTFile.open("./opacityTableOverwritten.csv", std::ios_base::app);
  //kTFile<<"table value"<<","<<"free-free value"<<","<<"ratio"<<","<<"frequency(Hz)"<<","<<"temperature(K)"<<","<<"density(g/cm3)"<<std::endl;
  // planck mean for each frequency group
  for(int j=0; j<num_temps; ++j) {
    for(int i=0; i<num_rho; ++i) {
      double min = 1.e40;
      double max = 1.e-40;
      for(int k=0; k<num_freqs; ++k) {
        min = (min > plan_tab(k,j,i)) ? plan_tab(k,j,i) : min;
        max = (max < plan_tab(k,j,i)) ? plan_tab(k,j,i) : max;
      }
      if (max/min < 1.2) {
        for(int k=0; k<num_freqs; ++k) {
          double partA = 4*pow(Physics::e,6.)/(3*Physics::m_e*Physics::c*Physics::h);
          double partB = std::sqrt(2.0*Math::pi/(3.0*Physics::k_b*temp_grid(j)*Physics::m_e));
          double gaunt_factor = 1.0; //approximate it as this because shouldn't impact too much
          double nu = freq_grid(k) / Physics::h;
          
          double n_e = have_nfree ? rho_grid(i) * nfree_tab(j,i) / (abar * Physics::m_u)
              : ne_ni*rho_grid(i) / (mu * Physics::m_p);
          double n_i = rho_grid(i) / (mu * Physics::m_p);
          //note that I hardcoded in the 0.5 mean molecular weight here
          double coefficient = partA*partB*n_e*n_i*(1.0 - std::exp(-Physics::h*nu/ (Physics::k_b * temp_grid(j))))*gaunt_factor/(nu*nu*nu);
          //kTFile<<plan_tab(k,j,i)<<","<<coefficient<<","<<plan_tab(k,j,i)/coefficient<< ","<<nu<<","<<temp_grid(j)<<","<<rho_grid(i)<<std::endl;
          plan_tab(k,j,i) = coefficient;
          ross_tab(k,j,i) = coefficient;
        }
      }/*else{
        //manually check if the tables always deviated from free free or if it's a new thing

        for(int k=0; k<num_freqs; ++k) {
          double partA = 4*pow(Physics::e,6.)/(3*Physics::m_e*Physics::c*Physics::h);
          double partB = std::sqrt(2.0*Math::pi/(3.0*Physics::k_b*temp_grid(j)*Physics::m_e));
          double gaunt_factor = 1.0; //approximate it as this because shouldn't impact too much
          double nu = freq_grid(k) / Physics::h;
          double coefficient = partA*partB*(rho_grid(i)/(0.6*Physics::m_p))*(rho_grid(i)/(0.6*Physics::m_p))*(1.0 - std::exp(-Physics::h*nu/ (Physics::k_b * temp_grid(j))))*gaunt_factor/(nu*nu*nu);
          kTFile<<plan_tab(k,j,i)<<","<<coefficient<<","<<plan_tab(k,j,i)/coefficient<< ","<<nu<<","<<temp_grid(j)<<","<<rho_grid(i)<<std::endl;
        }
      }*/
     //my version of the free-free opacity calculation
     /*for(int k=0; k<num_freqs; ++k) {
           double partA = 4*pow(Physics::e,6.)/(3*Physics::m_e*Physics::c*Physics::h);
           double partB = std::sqrt(2.0*Math::pi/(3.0*Physics::k_b*temp_grid(j)*Physics::m_e));
           double gaunt_factor = 1.0; //approximate it as this because shouldn't impact too much
           //double n_cgs = rho_cgs / (plasma_mu * Physics::m_p);
           double nu = freq_grid(k) / Physics::h;
           double coefficient = partA*partB*(rho_grid(i)/(0.6*Physics::m_p))*(rho_grid(i)/(0.6*Physics::m_p))*(1.0 - std::exp(-Physics::h*nu/ (Physics::k_b * temp_grid(j))))*gaunt_factor/(nu*nu*nu);
           plan_tab(k,j,i) = coefficient;
      }*/
    }
  }
  //kTFile.close();
  
  //interpolate to uniform log T grid
  InterpolateToUniformTLog();
  
  // Close input file
  fclose(opac_file);

  // Calculate elapsed time
  return omp_get_wtime() - time_start;

}

void OpacityTableReader::InterpolateToUniformTLog(){
  //have a holder for the original, non-uniform temp grid so that we can refer to it
  Array<double> temp_grid_holder;
  temp_grid_holder.Allocate(num_temps);
  temp_grid_holder.CopyFrom(temp_grid,0,0,num_temps);
  Array<double> plan_tab_holder;
  plan_tab_holder.Allocate(num_freqs,num_temps,num_rho);
  plan_tab_holder.CopyFrom(plan_tab,0,0,plan_tab.GetNumBytes()/sizeof(double));
  Array<double> ross_tab_holder;
  ross_tab_holder.Allocate(num_freqs,num_temps,num_rho);
  ross_tab_holder.CopyFrom(ross_tab,0,0,ross_tab.GetNumBytes()/sizeof(double));
  Array<double> nfree_tab_holder;
  if (have_nfree)
  {
    nfree_tab_holder.Allocate(num_temps,num_rho);
    nfree_tab_holder.CopyFrom(nfree_tab,0,0,nfree_tab.GetNumBytes()/sizeof(double));
  }
  int temp_indices[num_temps];
  int num_found = 0;

  temp_indices[0] = 0;

  //we start at the second index because we know the first and the last must be the same btwn both grids
  for(int i=1; i<num_temps-1; ++i){
    //update the true temp_grid to be uniform in log
    temp_grid(i) = pow(10.0, tmin + i * dlt);

    //identify which two points in the non-uniform grid you are between by performing binary searc
    int low = temp_indices[i-1];
    temp_indices[i] = low;
    int high = num_temps - 2;
    
    while (low <= high) {
        int mid = low + std::floor((high - low) / 2);
        
        if (temp_grid_holder(mid)< temp_grid(i) && temp_grid_holder(mid+1) >= temp_grid(i)) {
            temp_indices[i] = mid;
            break;
        }
        else if (temp_grid_holder(mid+1) <= temp_grid(i)) {
            low = mid + 1;
        }
        else {
            high = mid - 1;
        }
    }

    //now that you have your upper and lower t bounds, interpolate the opacities to the uniform log T grid
    for(int f=0;f<num_freqs;++f){
      for(int r=0;r<num_rho;++r){
        double plan_opacity_low = plan_tab_holder(f,temp_indices[i],r);
        double ross_opacity_low = ross_tab_holder(f,temp_indices[i],r);
        double plan_opacity_high = plan_tab_holder(f,temp_indices[i]+1,r);
        double ross_opacity_high = ross_tab_holder(f,temp_indices[i]+1,r);

        double t_low = temp_grid_holder(temp_indices[i]);
        double t_high = temp_grid_holder(temp_indices[i]+1);
        double t_target = temp_grid(i);

        plan_tab(f,i,r) = plan_opacity_low + (plan_opacity_high - plan_opacity_low)*(t_target - t_low)/(t_high - t_low);
        ross_tab(f,i,r) = ross_opacity_low + (ross_opacity_high - ross_opacity_low)*(t_target - t_low)/(t_high - t_low);

        if(plan_tab(f,i,r)<0){
          std::cout<<"negative opacity. prev value "<<plan_opacity_low<< " next value "<<plan_opacity_high<<" indice "<<temp_indices[i]<<std::endl;
        }
      }
    }

    // same resampling for the free electrons per atom
    if (have_nfree)
    {
      double t_low = temp_grid_holder(temp_indices[i]);
      double t_high = temp_grid_holder(temp_indices[i]+1);
      double frac = (temp_grid(i) - t_low) / (t_high - t_low);
      for (int r = 0; r < num_rho; ++r)
        nfree_tab(i,r) = nfree_tab_holder(temp_indices[i],r) * (1.0 - frac)
            + nfree_tab_holder(temp_indices[i]+1,r) * frac;
    }
  }

  temp_grid_holder.Deallocate();
  plan_tab_holder.Deallocate();
  ross_tab_holder.Deallocate();
  nfree_tab_holder.Deallocate();
}

//--------------------------------------------------------------------------------------------------

// Free-electron file reader
// Notes:
//   Reads the free electrons per atom written by tops_regrid.py (_nfree.txt) and checks that its
//       grid is the opacity table's. Must be called before InterpolateToUniformTLog().
//   Format: comment lines starting with '#', one of which holds "Abar = <value>"; then nT, nrho;
//       nT temperatures (keV); nrho densities (g/cm^3); nT rows of nrho values of N_free.
//   Adapted from OpacityTable::ReadNFree() in athena/src/monte_carlo/opacity_table.cpp.
void OpacityTableReader::ReadNFree()
{
  FILE *file = std::fopen(nfree_file.c_str(), "r");
  if (file == nullptr)
  {
    std::ostringstream msg;
    msg << "Could not open opacity_nfree_file " << nfree_file << ".";
    throw BlacklightException(msg.str().c_str());
  }

  // Header comments; the line with "Abar =" carries the mean atomic weight
  abar = 0.0;
  char line[1024];
  int ch;
  while ((ch = std::fgetc(file)) == '#')
  {
    if (std::fgets(line, sizeof(line), file) == nullptr)
      break;
    const char *pos = std::strstr(line, "Abar =");
    if (pos != nullptr)
      abar = std::atof(pos + 6);
  }
  if (ch != EOF)
    std::ungetc(ch, file);
  if (abar <= 0.0)
  {
    std::fclose(file);
    std::ostringstream msg;
    msg << nfree_file << ": no \"# Abar = <value>\" line in the header.";
    throw BlacklightException(msg.str().c_str());
  }

  // Grid sizes, which must be the opacity table's
  int nt = 0, nr = 0, num_read = 0;
  num_read += std::fscanf(file, "%d", &nt);
  num_read += std::fscanf(file, "%d", &nr);
  if (num_read != 2 or nt != num_temps or nr != num_rho)
  {
    std::fclose(file);
    std::ostringstream msg;
    msg << nfree_file << ": " << nt << " temperatures and " << nr << " densities; the opacity "
        << "table has " << num_temps << " and " << num_rho << ".";
    throw BlacklightException(msg.str().c_str());
  }

  // Grids, which must match the opacity table's to the file's 5 digits
  const double keverg = 1.602176634e-9;
  for (int j = 0; j < num_temps; ++j)
  {
    double t_kev = 0.0;
    num_read += std::fscanf(file, "%lf", &t_kev);
    double t_k = t_kev * keverg / Physics::k_b;
    if (std::abs(t_k / temp_grid(j) - 1.0) > 1.0e-3)
    {
      std::fclose(file);
      std::ostringstream msg;
      msg << nfree_file << ": temperature " << j << " is " << t_k << " K; the opacity table's is "
          << temp_grid(j) << " K.";
      throw BlacklightException(msg.str().c_str());
    }
  }
  for (int i = 0; i < num_rho; ++i)
  {
    double r = 0.0;
    num_read += std::fscanf(file, "%lf", &r);
    if (std::abs(r / rho_grid(i) - 1.0) > 1.0e-3)
    {
      std::fclose(file);
      std::ostringstream msg;
      msg << nfree_file << ": density " << i << " is " << r << " g/cm^3; the opacity table's is "
          << rho_grid(i) << " g/cm^3.";
      throw BlacklightException(msg.str().c_str());
    }
  }

  // Values
  nfree_tab.Deallocate();
  nfree_tab.Allocate(num_temps, num_rho);
  double nfree_min = 1.0e99;
  double nfree_max = 0.0;
  for (int j = 0; j < num_temps; ++j)
    for (int i = 0; i < num_rho; ++i)
    {
      num_read += std::fscanf(file, "%lf", &nfree_tab(j,i));
      nfree_min = std::min(nfree_min, nfree_tab(j,i));
      nfree_max = std::max(nfree_max, nfree_tab(j,i));
    }
  std::fclose(file);
  if (num_read != 2 + num_temps + num_rho + num_temps * num_rho)
  {
    std::ostringstream msg;
    msg << nfree_file << ": read " << num_read << " values, expected "
        << 2 + num_temps + num_rho + num_temps * num_rho << ".";
    throw BlacklightException(msg.str().c_str());
  }
  have_nfree = true;
  std::cout << "Free electrons per atom from " << nfree_file << ": Abar = " << abar << ", N_free "
      << nfree_min << " to " << nfree_max << "; sets the electron density." << std::endl;
}

//--------------------------------------------------------------------------------------------------

// Electron density from the free-electron table
// Inputs:
//   temp: electron temperature in K
//   rho: mass density in g/cm^3
// Outputs:
//   returned value: n_e = rho N_free / (Abar m_u) in cm^-3
// Notes:
//   Bilinear in (log T, log rho) on the resampled uniform grid. Off the grid the weights are clamped
//       to its edge, as in the Athena++ MC (OpacityTable::NFree()).
double OpacityTableReader::ElectronDensity(double temp, double rho) const
{
  double xi = (std::log10(rho) - rmin) / dlr;
  double xj = (std::log10(temp) - tmin) / dlt;
  int i = std::min(std::max(static_cast<int>(std::floor(xi)), 0), num_rho - 2);
  int j = std::min(std::max(static_cast<int>(std::floor(xj)), 0), num_temps - 2);
  double fi = std::min(std::max(xi - i, 0.0), 1.0);
  double fj = std::min(std::max(xj - j, 0.0), 1.0);
  double n_free = (1.0 - fj) * ((1.0 - fi) * nfree_tab(j,i) + fi * nfree_tab(j,i+1))
      + fj * ((1.0 - fi) * nfree_tab(j+1,i) + fi * nfree_tab(j+1,i+1));
  return rho * n_free / (abar * Physics::m_u);
}