// Blacklight geodesic integrator

// C++ headers
#include <cmath>     // abs, acos, cos, sqrt
#include <optional>  // optional
#include <string>    // string

// Library headers
#include <omp.h>  // omp_get_wtime

// Blacklight headers
#include "geodesic_integrator.hpp"
#include "../blacklight.hpp"                                 // enums
#include "../input_reader/input_reader.hpp"                  // InputReader
#include "../radiation_integrator/radiation_integrator.hpp"  // RadiationIntegrator
#include "../utils/exceptions.hpp"                           // BlacklightException

//--------------------------------------------------------------------------------------------------

// Geodesic integrator constructor
// Inputs:
//   p_input_reader: pointer to object containing input parameters
GeodesicIntegrator::GeodesicIntegrator(const InputReader *p_input_reader)
{
  // Copy general input data
  model_type = p_input_reader->model_type.value();

  // Copy checkpoint parameters
  checkpoint_geodesic_save = p_input_reader->checkpoint_geodesic_save.value();
  checkpoint_geodesic_load = p_input_reader->checkpoint_geodesic_load.value();
  if (checkpoint_geodesic_save and checkpoint_geodesic_load)
    throw BlacklightException("Cannot both save and load a geodesic checkpoint.");
  if (checkpoint_geodesic_save or checkpoint_geodesic_load)
    checkpoint_geodesic_file = p_input_reader->checkpoint_geodesic_file.value();

  // Copy camera parameters
  camera_type = p_input_reader->camera_type.value();
  camera_r = p_input_reader->camera_r.value();
  camera_th = p_input_reader->camera_th.value();
  camera_ph = p_input_reader->camera_ph.value();
  camera_urn = p_input_reader->camera_urn.value();
  camera_uthn = p_input_reader->camera_uthn.value();
  camera_uphn = p_input_reader->camera_uphn.value();
  camera_k_r = p_input_reader->camera_k_r.value();
  camera_k_th = p_input_reader->camera_k_th.value();
  camera_k_ph = p_input_reader->camera_k_ph.value();
  camera_rotation = p_input_reader->camera_rotation.value();
  camera_width = p_input_reader->camera_width.value();
  camera_resolution = p_input_reader->camera_resolution.value();

  
  if (camera_resolution <= 0)
    throw BlacklightException("Must have positive camera_resolution.");
  camera_pole = p_input_reader->camera_pole.value();

  // Copy ray-tracing parameters
  ray_flat = p_input_reader->ray_flat.value();
  ray_terminate = p_input_reader->ray_terminate.value();
  if (ray_terminate != RayTerminate::photon)
    ray_factor = p_input_reader->ray_factor.value();
  ray_integrator = p_input_reader->ray_integrator.value();
  ray_step = p_input_reader->ray_step.value();
  ray_max_steps = p_input_reader->ray_max_steps.value();
  if (ray_max_steps <= 0)
    throw BlacklightException("Must have positive ray_max_steps.");
  if (ray_integrator == RayIntegrator::dp)
  {
    ray_max_retries = p_input_reader->ray_max_retries.value();
    if (ray_max_retries <= 0)
      throw BlacklightException("Must have nonnegative ray_max_retries.");
    ray_tol_abs = p_input_reader->ray_tol_abs.value();
    ray_tol_rel = p_input_reader->ray_tol_rel.value();
  }

  // Copy image parameters
  image_num_frequencies = p_input_reader->image_num_frequencies.value();
  if (image_num_frequencies == 1)
  {
    image_frequency = p_input_reader->image_frequency.value();
    if (image_frequency <= 0.0)
      throw BlacklightException("Must choose positive image_frequency.");
  }
  else if (image_num_frequencies > 1)
  {
    image_frequency_start = p_input_reader->image_frequency_start.value();
    if (image_frequency_start <= 0.0)
      throw BlacklightException("Must choose positive image_frequency_start.");
    image_frequency_end = p_input_reader->image_frequency_end.value();
    if (image_frequency_end <= 0.0)
      throw BlacklightException("Must choose positive image_frequency_end.");
    image_frequency_spacing = p_input_reader->image_frequency_spacing.value();
  }
  else
    throw BlacklightException("Must have positive image_num_frequencies.");
  image_normalization = p_input_reader->image_normalization.value();

  // Copy adaptive parameters
  adaptive_max_level = p_input_reader->adaptive_max_level.value();
  if (adaptive_max_level > 0)
  {
    adaptive_block_size = p_input_reader->adaptive_block_size.value();
    if (adaptive_block_size <= 0)
      throw BlacklightException("Must have positive adaptive_block_size.");
    if (camera_resolution % adaptive_block_size != 0)
      throw BlacklightException("Must have adaptive_block_size divide camera_resolution.");
  }

  // Set and calculate geometry data
  if (model_type == ModelType::simulation)
  {
    bh_m = 1.0;
    bh_a = p_input_reader->simulation_a.value();
  }
  else if (model_type == ModelType::formula)
  {
    bh_m = 1.0;
    std::string formula_name = p_input_reader->formula_name.value();
    if(formula_name == "Gold+2020"){
      bh_a = p_input_reader->formula_spin.value();
    }else if(formula_name == "spherical"){
      bh_a = 0.0;
    }
  }
  r_horizon = bh_m + std::sqrt(bh_m * bh_m - bh_a * bh_a);
  if (ray_terminate == RayTerminate::photon)
    r_terminate = 2.0 * bh_m * (1.0 + std::cos(2.0 / 3.0 * std::acos(-std::abs(bh_a) / bh_m)));
  else if (ray_terminate == RayTerminate::multiplicative)
    r_terminate = r_horizon * ray_factor;
  else if (ray_terminate == RayTerminate::additive)
    r_terminate = r_horizon + ray_factor;
  else if (ray_terminate == RayTerminate::absolute)
    r_terminate = ray_factor;

  // Copy split parameters
  // Adaptive ray tracing always splits, with each split block being exactly one root-level
  // adaptive block, so that only one block's geodesics (at all levels) are in memory at once.
  split_block_size = p_input_reader->split_block_size.value();
  if (split_block_size < 0)
    throw BlacklightException("Must have nonnegative split_block_size.");
  if (adaptive_max_level > 0)
  {
    if (split_block_size != 0 and split_block_size != adaptive_block_size)
      BlacklightWarning("Adaptive ray tracing splits image into adaptive blocks; "
          "ignoring split_block_size.");
    split_block_size = adaptive_block_size;
  }
  split_on = split_block_size > 0 and split_block_size < camera_resolution;
  if (split_on)
  {
    if (camera_resolution % split_block_size != 0)
      throw BlacklightException("Must have split_block_size divide camera_resolution.");
    if (checkpoint_geodesic_save or checkpoint_geodesic_load)
      throw BlacklightException("Cannot use geodesic checkpoints with split blocks "
          "(split_block_size > 0 or adaptive_max_level > 0).");
  }

  // Calculate number of pixels
  camera_num_pix_full = camera_resolution * camera_resolution;
  camera_num_pix = camera_num_pix_full;

  // Prepare bookkeeping for splitting image into blocks (single block covering image if off)
  split_resolution = split_on ? split_block_size : camera_resolution;
  split_linear_blocks = camera_resolution / split_resolution;
  split_num_blocks = split_linear_blocks * split_linear_blocks;
  split_block = 0;
  split_pix_u0 = 0;
  split_pix_v0 = 0;

  // Allocate space for camera data
  camera_loc = new Array<int>[adaptive_max_level+1];
  camera_pos = new Array<double>[adaptive_max_level+1];
  camera_dir = new Array<double>[adaptive_max_level+1];

  // Allocate space for image data
  momentum_factors = new Array<double>[adaptive_max_level+1];

  // Allocate space for geodesic data
  geodesic_num_steps = new int[adaptive_max_level+1];
  sample_flags = new Array<bool>[adaptive_max_level+1];
  sample_num = new Array<int>[adaptive_max_level+1];
  sample_pos = new Array<double>[adaptive_max_level+1];
  sample_dir = new Array<double>[adaptive_max_level+1];
  sample_len = new Array<double>[adaptive_max_level+1];

  // Prepare bookkeeping for adaptive refinement
  if (adaptive_max_level > 0)
  {
    linear_root_blocks = camera_resolution / adaptive_block_size;
    block_num_pix = adaptive_block_size * adaptive_block_size;
    camera_loc[0].Allocate(1, 2);  // single root block per split block; see SetSplitBlock()
    camera_loc[0](0,0) = 0;
    camera_loc[0](0,1) = 0;
  }
}

//--------------------------------------------------------------------------------------------------

// Geodesic integrator destructor
GeodesicIntegrator::~GeodesicIntegrator()
{
  for (int level = 0; level <= adaptive_max_level; level++)
  {
    camera_loc[level].Deallocate();
    camera_pos[level].Deallocate();
    camera_dir[level].Deallocate();
    momentum_factors[level].Deallocate();
    sample_flags[level].Deallocate();
    sample_num[level].Deallocate();
    sample_pos[level].Deallocate();
    sample_dir[level].Deallocate();
    sample_len[level].Deallocate();
  }
  delete[] camera_loc;
  delete[] camera_pos;
  delete[] camera_dir;
  delete[] momentum_factors;
  delete[] geodesic_num_steps;
  delete[] sample_flags;
  delete[] sample_num;
  delete[] sample_pos;
  delete[] sample_dir;
  delete[] sample_len;
}

//--------------------------------------------------------------------------------------------------

// Function for selecting which block of pixels subsequent calls to Integrate() will compute
// Inputs:
//   block: index (starting at 0, raster order from bottom-left) of split block
// Outputs: (none)
// Notes:
//   Frees all per-pixel data from any previously computed block.
//   Sets camera_num_pix, split_block, split_pix_u0, and split_pix_v0.
//   If adaptive ray tracing is on, the split block is exactly one root-level adaptive block, and
//       camera_loc[0] is set to its location in whole-image block coordinates.
//   Does nothing beyond freeing data if splitting is off and block is 0.
void GeodesicIntegrator::SetSplitBlock(int block)
{
  // Free memory from previous block
  FreePixelData();

  // Locate block
  if (block < 0 or block >= split_num_blocks)
    throw BlacklightException("Invalid split block index.");
  split_block = block;
  split_pix_v0 = block / split_linear_blocks * split_resolution;
  split_pix_u0 = block % split_linear_blocks * split_resolution;
  camera_num_pix = split_resolution * split_resolution;

  // Record location of the root-level adaptive block that is this split block
  if (adaptive_max_level > 0)
  {
    camera_loc[0](0,0) = split_pix_v0 / adaptive_block_size;
    camera_loc[0](0,1) = split_pix_u0 / adaptive_block_size;
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function for freeing all per-pixel camera and geodesic data
// Inputs: (none)
// Outputs: (none)
// Notes:
//   Keeps image_frequencies and camera_loc[0], which other objects reference.
//   Used when processing the image one split block at a time, so only one block's geodesics are
//       ever held in memory.
void GeodesicIntegrator::FreePixelData()
{
  for (int level = 0; level <= adaptive_max_level; level++)
  {
    if (level > 0)
      camera_loc[level].Deallocate();
    camera_pos[level].Deallocate();
    camera_dir[level].Deallocate();
    momentum_factors[level].Deallocate();
    sample_flags[level].Deallocate();
    sample_num[level].Deallocate();
    sample_pos[level].Deallocate();
    sample_dir[level].Deallocate();
    sample_len[level].Deallocate();
  }
  geodesic_pos.Deallocate();
  geodesic_dir.Deallocate();
  geodesic_len.Deallocate();
  return;
}

//--------------------------------------------------------------------------------------------------

// Top-level function for integrating geodesics
// Inputs: (none)
// Outputs:
//   returned value: execution time in seconds
double GeodesicIntegrator::Integrate()
{
  // Prepare timer
  double time_start = omp_get_wtime();

  // Reset adaptive level counter
  adaptive_level = 0;

  // Load data from checkpoint
  if (checkpoint_geodesic_load)
    LoadGeodesics();

  // Calculate geodesics
  if (not checkpoint_geodesic_load)
  {
    InitializeCamera();
    if (ray_integrator == RayIntegrator::dp)
      IntegrateGeodesicsDP();
    else if (ray_integrator == RayIntegrator::rk4)
      IntegrateGeodesicsRK4();
    else if (ray_integrator == RayIntegrator::rk2)
      IntegrateGeodesicsRK2();
    ReverseGeodesics();
  }

  // Save data to checkpoint
  if (checkpoint_geodesic_save)
    SaveGeodesics();

  // Calculate elapsed time
  return omp_get_wtime() - time_start;
}

//--------------------------------------------------------------------------------------------------

// Function for augmenting rays at new refinement level
// Inputs:
//   p_radiation_integrator: pointer to object containing processed image
// Outputs:
//   returned value: execution time in seconds
// Notes:
//   Acquires values from RadiationIntegrator that were not available at construction.
double GeodesicIntegrator::AddGeodesics(const RadiationIntegrator *p_radiation_integrator)
{
  // Prepare timer
  double time_start = omp_get_wtime();

  // Increment adaptive level counter
  adaptive_level++;

  // Acquire refinement data
  block_counts = p_radiation_integrator->block_counts;
  refinement_flags = p_radiation_integrator->refinement_flags;

  // Calculate geodesics
  AugmentCamera();
  if (ray_integrator == RayIntegrator::dp)
    IntegrateGeodesicsDP();
  else if (ray_integrator == RayIntegrator::rk4)
    IntegrateGeodesicsRK4();
  else if (ray_integrator == RayIntegrator::rk2)
    IntegrateGeodesicsRK2();
  ReverseGeodesics();

  // Calculate elapsed time
  return omp_get_wtime() - time_start;
}
