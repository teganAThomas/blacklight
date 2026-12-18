// Blacklight main file

// C++ headers
#include <algorithm> // max
#include <iomanip>   // setprecision
#include <iostream>  // cout
#include <ios>       // ios_base
#include <optional>  // bad_optional_access, optional
#include <string>    // string

// Library headers
#include <omp.h>  // omp_get_wtime, omp_set_num_threads

// Blacklight headers
#include "blacklight.hpp"
#include "geodesic_integrator/geodesic_integrator.hpp"    // GeodesicIntegrator
#include "input_reader/input_reader.hpp"                  // InputReader
#include "output_writer/output_writer.hpp"                // OutputWriter
#include "radiation_integrator/radiation_integrator.hpp"  // RadiationIntegrator
#include "simulation_reader/simulation_reader.hpp"        // SimulationReader
#include "opacity_table_reader/opacity_table_reader.hpp"  // OpacityTableReader
#include "mc_reader/mc_reader.hpp"
#include "utils/exceptions.hpp"                           // BlacklightException

//--------------------------------------------------------------------------------------------------

// Main function
// Inputs:
//   argc: number of command-line arguments
//   argv: array of command-line argument strings
// Outputs:
//   returned value:
//     0: successful execution
//     1: error
int main(int argc, char *argv[])
{
  // Prepare timers
  double time_start = omp_get_wtime();
  double time_geodesic = 0.0;
  double time_read = 0.0;
  double time_opacity = 0.0;
  double time_mc = 0.0;
  double time_sample = 0.0;
  double time_image = 0.0;
  double time_render = 0.0;

  // Parse command-line inputs
  /*if (argc != 2)
  {
    std::cout << "Error: Must give a single input file.\n";
    return 1;
  }*/
  const std::string input_file(argv[1]);
  std::string command_inputs = "\n";
  
  for(int i=0;i<argc-2;i++){
    command_inputs.append(argv[2+i]);
    command_inputs.push_back('\n');
  }

  // Prepare pointers to objects
  InputReader *p_input_reader;
  GeodesicIntegrator *p_geodesic_integrator;
  SimulationReader *p_simulation_reader;
  OpacityTableReader *p_opacity_table_reader;
  MCReader *p_mc_reader;
  RadiationIntegrator *p_radiation_integrator;
  OutputWriter *p_output_writer;

  // Read input file
  int num_runs;
  try
  {
    p_input_reader = new InputReader(input_file,command_inputs);
    num_runs = p_input_reader->Read();
  }
  catch (const BlacklightException &exception)
  {
    std::cout << exception.what();
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not read input file.\n";
    return 1;
  }

  // Set number of threads to use
  try
  {
    omp_set_num_threads(p_input_reader->num_threads.value());
  }
  catch (const std::bad_optional_access &exception)
  {
    std::cout << "Error: num_threads not specified in input file.\n";
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not set number of threads.\n";
    return 1;
  }

  // Define camera and integrate geodesics (only for first block of pixels if image is split)
  bool split_on = false;
  int split_num_blocks = 1;
  int split_output_interval = 1;
  try
  {
    p_geodesic_integrator = new GeodesicIntegrator(p_input_reader);
    split_on = p_geodesic_integrator->split_on;
    split_num_blocks = p_geodesic_integrator->split_num_blocks;
    //WANT TO GET RID OF SPLIT OUTPUT INTERVAL POTENTIALLY. NOT SURE HOW MUCH DATA IT SAVES
    split_output_interval = p_input_reader->split_output_interval.value();
    if (split_output_interval < 0)
      throw BlacklightException("Must have nonnegative split_output_interval.");
    if (split_output_interval == 0)  // automatic: about 10 partial outputs per image
      split_output_interval = std::max(1, split_num_blocks / 10);
    if (split_on)
    {
      std::cout << "Splitting image into " << split_num_blocks << " blocks of "
          << p_geodesic_integrator->split_resolution << "x"
          << p_geodesic_integrator->split_resolution << " pixels"
          << (p_input_reader->adaptive_max_level.value() > 0 ? " (one per adaptive root block)" : "")
          << ".\n" << std::flush;
      p_geodesic_integrator->SetSplitBlock(0);
    }
    time_geodesic += p_geodesic_integrator->Integrate();
  }
  catch (const BlacklightException &exception)
  {
    std::cout << exception.what();
    return 1;
  }
  catch (const std::bad_optional_access &exception)
  {
    std::cout << "Error: GeodesicIntegrator unable to find all needed values in input file.\n";
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not integrate geodesics.\n";
    return 1;
  }

  // Set up simulation reader
  try
  {
    p_simulation_reader = new SimulationReader(p_input_reader);
  }
  catch (const BlacklightException &exception)
  {
    std::cout << exception.what();
    return 1;
  }
  catch (const std::bad_optional_access &exception)
  {
    std::cout << "Error: SimulationReader unable to find all needed values in input file.\n";
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not set up SimulationReader.\n";
    return 1;
  }

  // Set up opacity table reader
  try
  {
    p_opacity_table_reader = new OpacityTableReader(p_input_reader);
  }
  catch (const BlacklightException &exception)
  {
    std::cout << exception.what();
    return 1;
  }
  catch (const std::bad_optional_access &exception)
  {
    std::cout << "Error: OpacityTableReader unable to find all needed values in input file.\n";
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not set up OpacityTableReader.\n";
    return 1;
  }

  // Set up opacity table reader
  try
  {
    p_mc_reader = new MCReader(p_input_reader,p_simulation_reader);
  }
  catch (const BlacklightException &exception)
  {
    std::cout << exception.what();
    return 1;
  }
  catch (const std::bad_optional_access &exception)
  {
    std::cout << "Error: MCReader unable to find all needed values in input file.\n";
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not set up MCReader.\n";
    return 1;
  }

  // Set up radiation integrator
  try
  {
    p_radiation_integrator =
        new RadiationIntegrator(p_input_reader, p_geodesic_integrator, p_simulation_reader, p_opacity_table_reader,p_mc_reader);
  }
  catch (const BlacklightException &exception)
  {
    std::cout << exception.what();
    return 1;
  }
  catch (const std::bad_optional_access &exception)
  {
    std::cout << "Error: RadiationIntegrator unable to find all needed values in input file.\n";
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not set up RadiationIntegrator.\n";
    return 1;
  }

  // Set up output writer
  try
  {
    p_output_writer =
        new OutputWriter(p_input_reader, p_geodesic_integrator, p_radiation_integrator);
  }
  catch (const BlacklightException &exception)
  {
    std::cout << exception.what();
    return 1;
  }
  catch (const std::bad_optional_access &exception)
  {
    std::cout << "Error: OutputWriter unable to find all needed values in input file.\n";
    return 1;
  }
  catch (...)
  {
    std::cout << "Error: Could not set up OutputWriter.\n";
    return 1;
  }

  // Go through runs
  for (int n = 0; n < num_runs; n++)
  {
    // Read simulation file
    try
    {
      time_read += p_simulation_reader->Read(n);
    }
    catch (const BlacklightException &exception)
    {
      std::cout << exception.what();
      return 1;
    }
    catch (...)
    {
      std::cout << "Error: Could not read simulation file.\n";
      return 1;
    }

    // Read opacity file
    try
    {
      time_opacity += p_opacity_table_reader->Read(n);
    }
    catch (const BlacklightException &exception)
    {
      std::cout << exception.what();
      return 1;
    }
    catch (...)
    {
      std::cout << "Error: Could not read opacity table file.\n";
      return 1;
    }

    // Read MC file
    try
    {
      time_mc += p_mc_reader->Read(n);
    }
    catch (const BlacklightException &exception)
    {
      std::cout << exception.what();
      return 1;
    }
    catch (...)
    {
      std::cout << "Error: Could not read MC file.\n";
      return 1;
    }

    // Prepare to assemble image from blocks
    if (split_on)
      p_output_writer->ResetSplitAccumulation();

    // Go through blocks of pixels (just one, covering whole image, if not splitting)
    for (int block = 0; block < split_num_blocks; block++)
    {
      // Integrate geodesics for this block, reusing simulation data already in memory
      if (split_on)
        try
        {
          if (n > 0 or block > 0)
          {
            p_geodesic_integrator->SetSplitBlock(block);
            time_geodesic += p_geodesic_integrator->Integrate();
          }
          p_radiation_integrator->SetSplitBlock(p_geodesic_integrator);
        }
        catch (const BlacklightException &exception)
        {
          std::cout << exception.what();
          return 1;
        }
        catch (...)
        {
          std::cout << "Error: Could not integrate geodesics.\n";
          return 1;
        }

      // Iterate with adaptive refinement
      bool adaptive_complete = false;
      while (not adaptive_complete)
      {
        // Integrate radiation
        try
        {
          adaptive_complete =
              p_radiation_integrator->Integrate(n, &time_sample, &time_image, &time_render);
        }
        catch (const BlacklightException &exception)
        {
          std::cout << exception.what();
          return 1;
        }
        catch (...)
        {
          std::cout << "Error: Could not integrate radiation.\n";
          return 1;
        }

        // Sample additional geodesics
        if (not adaptive_complete)
          try
          {
            time_geodesic += p_geodesic_integrator->AddGeodesics(p_radiation_integrator);
          }
          catch (const BlacklightException &exception)
          {
            std::cout << exception.what();
            return 1;
          }
          catch (...)
          {
            std::cout << "Error: Could not integrate geodesics.\n";
            return 1;
          }
      }

      // Add block to image, free its memory, and periodically write partial output
      if (split_on)
        try
        {
          p_output_writer->AccumulateSplitBlock();
          p_radiation_integrator->FreePixelData();
          p_geodesic_integrator->FreePixelData();
          bool last_block = block == split_num_blocks - 1;
          //if (last_block or (block + 1) % split_output_interval == 0)
          //{
          if ((block + 1) % split_output_interval == 0)
          {
            //if (not last_block)
              p_output_writer->Write(n);
            //std::cout << "Completed block " << block + 1 << " of " << split_num_blocks << ".\n"
              //  << std::flush;
          }
        }
        catch (const BlacklightException &exception)
        {
          std::cout << exception.what();
          return 1;
        }
        catch (...)
        {
          std::cout << "Error: Could not assemble or write output.\n";
          return 1;
        }
    }

    // Write output
    try
    {
      p_output_writer->Write(n);
    }
    catch (const BlacklightException &exception)
    {
      std::cout << exception.what();
      return 1;
    }
    catch (...)
    {
      std::cout << "Error: Could not write output file.\n";
      return 1;
    }
  }
  
  // Free memory
  delete p_output_writer;
  delete p_radiation_integrator;
  delete p_simulation_reader;
  delete p_opacity_table_reader;
  delete p_mc_reader;
  delete p_geodesic_integrator;
  delete p_input_reader;

  // Report timings
  double time_full = omp_get_wtime() - time_start;
  std::cout << std::setprecision(7);
  std::cout << "\nCalculation completed.";
  std::cout << "\nElapsed time:            " << time_full << " s";
  std::cout << "\n  Integrating geodesics: " << time_geodesic << " s";
  std::cout << "\n  Reading simulation:    " << time_read << " s";
  std::cout << "\n  Reading opacity table: " << time_opacity << " s";
  std::cout << "\n  Reading MC file:       " << time_mc << " s";
  std::cout << "\n  Sampling simulation:   " << time_sample << " s";
  std::cout << "\n  Integrating image:     " << time_image << " s";
  std::cout << "\n  Rendering:             " << time_render << " s";
  std::cout << "\n\n";

  // End program
  return 0;
}
