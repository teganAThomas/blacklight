// Blacklight output writer

// C++ headers
#include <cstdio>    // rename, snprintf
#include <fstream>   // ofstream
#include <ios>       // ios_base
#include <optional>  // optional
#include <sstream>   // ostringstream
#include <string>    // stoi, string
#include <vector>    // vector

// Blacklight headers
#include "output_writer.hpp"
#include "../blacklight.hpp"                                 // enums
#include "../geodesic_integrator/geodesic_integrator.hpp"    // GeodesicIntegrator
#include "../input_reader/input_reader.hpp"                  // InputReader
#include "../radiation_integrator/radiation_integrator.hpp"  // RadiationIntegrator
#include "../utils/array.hpp"                                // Array
#include "../utils/exceptions.hpp"                           // BlacklightException

//--------------------------------------------------------------------------------------------------

// Helpers for assembling whole-image arrays from split blocks
// Notes:
//   Arrays are viewed as (outer, pixel, inner), where either inner = 1 (pixel is the innermost
//       dimension, as in image and render arrays) or outer = 1 (pixel is the outermost dimension,
//       as in camera_loc, camera_pos, and camera_dir arrays).
namespace
{

// Copy root-level pixels of one split block into their places in a whole-image array
// Inputs:
//   src: block array, with split_resolution^2 pixels in block raster order
//   pixels_innermost: flag indicating pixel is innermost (true) or outermost (false) dimension
//   num_pix_full: number of pixels in whole image
//   resolution: number of pixels along each side of whole image
//   split_resolution: number of pixels along each side of split block
//   u0, v0: horizontal and vertical pixel offsets of split block in whole image
// Outputs:
//   full: whole-image array, allocated and NaN-filled first if needed
void ScatterRootPixels(Array<double> &full, const Array<double> &src, bool pixels_innermost,
    int num_pix_full, int resolution, int split_resolution, int u0, int v0)
{
  if (not src.allocated)
    return;
  long int num_pix_block = static_cast<long int>(split_resolution) * split_resolution;
  long int inner = pixels_innermost ? 1 : src.n1;
  long int outer = pixels_innermost ? src.n_tot / num_pix_block : 1;
  if (not full.allocated)
  {
    if (pixels_innermost)
      full.Allocate(src.n5, src.n4, src.n3, src.n2, num_pix_full);
    else
      full.Allocate(num_pix_full, src.n1);
    full.SetNaN();
  }
  for (long int o = 0; o < outer; o++)
    for (long int m = 0; m < num_pix_block; m++)
    {
      long int j = v0 + m / split_resolution;
      long int i = u0 + m % split_resolution;
      long int m_full = j * resolution + i;
      for (long int c = 0; c < inner; c++)
        full.data[(o * num_pix_full + m_full) * inner + c] =
            src.data[(o * num_pix_block + m) * inner + c];
    }
  return;
}

}  // namespace

//--------------------------------------------------------------------------------------------------

// Function for appending one block array's pixels to a buffer
// Inputs:
//   src: block array
//   pixels_innermost_: flag indicating pixel is innermost (true) or outermost (false) dimension
// Outputs: (none)
template<typename type> void PixelBuffer<type>::Append(const Array<type> &src,
    bool pixels_innermost_)
{
  if (not src.allocated)
    return;
  pixels_innermost = pixels_innermost_;
  if (pixels_innermost)
  {
    long int num_new = src.n1;
    long int outer = src.n_tot / num_new;
    n5 = src.n5;
    n4 = src.n4;
    n3 = src.n3;
    n2 = src.n2;
    data.reserve(data.size() + static_cast<std::size_t>(src.n_tot));
    for (long int p = 0; p < num_new; p++)
      for (long int o = 0; o < outer; o++)
        data.push_back(src.data[o * num_new + p]);
    num_pix += num_new;
  }
  else
  {
    n1 = src.n1;
    data.insert(data.end(), src.data, src.data + src.n_tot);
    num_pix += src.n2;
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function for building whole-level array from buffer
// Inputs: (none)
// Outputs:
//   dest: deallocated, then (if buffer is nonempty) allocated and filled in output layout
template<typename type> void PixelBuffer<type>::Assemble(Array<type> &dest) const
{
  dest.Deallocate();
  if (num_pix == 0)
    return;
  int num_pix_int = static_cast<int>(num_pix);
  if (pixels_innermost)
  {
    dest.Allocate(n5, n4, n3, n2, num_pix_int);
    long int outer = dest.n_tot / num_pix;
    for (long int p = 0; p < num_pix; p++)
      for (long int o = 0; o < outer; o++)
        dest.data[o * num_pix + p] = data[static_cast<std::size_t>(p * outer + o)];
  }
  else
  {
    dest.Allocate(num_pix_int, n1);
    for (long int n = 0; n < dest.n_tot; n++)
      dest.data[n] = data[static_cast<std::size_t>(n)];
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function for emptying buffer
template<typename type> void PixelBuffer<type>::Clear()
{
  std::vector<type>().swap(data);
  num_pix = 0;
  return;
}

//--------------------------------------------------------------------------------------------------

// Output writer constructor
// Inputs:
//   p_input_reader_: pointer to object containing input parameters
//   p_geodesic_integrator_: pointer to object containing ray data
//   p_radiation_integrator_: pointer to object containing processed image
// Notes:
//   File is not opened for writing until Write() function is called, in order to not bother keeping
//       an open file idle for the bulk of the computation, and because the file name might be
//       reformatted after this constructor is called.
OutputWriter::OutputWriter(const InputReader *p_input_reader_,
    const GeodesicIntegrator *p_geodesic_integrator_,
    const RadiationIntegrator *p_radiation_integrator_)
  : p_input_reader(p_input_reader_), p_geodesic_integrator(p_geodesic_integrator_),
    p_radiation_integrator(p_radiation_integrator_)
{
  // Copy general input data
  model_type = p_input_reader->model_type.value();

  // Copy output parameters
  output_format = p_input_reader->output_format.value();
  output_file = p_input_reader->output_file.value();
  if (output_format == OutputFormat::npz)
    output_camera = p_input_reader->output_camera.value();

  // Copy simulation parameters
  if (model_type == ModelType::simulation)
  {
    simulation_multiple = p_input_reader->simulation_multiple.value();
    if (simulation_multiple)
      simulation_start = p_input_reader->simulation_start.value();
  }

  mc_error = p_input_reader->mc_error.value();

  // Copy camera parameters
  if (output_format == OutputFormat::npz and output_camera)
    camera_type = p_input_reader->camera_type.value();
  camera_resolution = p_input_reader->camera_resolution.value();

  // Copy image parameters
  image_light = p_input_reader->image_light.value();
  image_num_frequencies = p_input_reader->image_num_frequencies.value();
  if (image_num_frequencies > 1 and not (output_format == OutputFormat::npz))
    throw BlacklightException("Only npz support multiple frequencies.");
  if (image_light and model_type == ModelType::simulation)
  {
    image_polarization = p_input_reader->image_polarization.value();
    if (image_polarization
        and not (output_format == OutputFormat::npz or output_format == OutputFormat::npy))
      throw BlacklightException("Only npz or npy outputs support polarization.");
  }
  opac_table = p_input_reader->opacity_table.value();
  image_time = p_input_reader->image_time.value();
  image_length = p_input_reader->image_length.value();
  image_lambda = p_input_reader->image_lambda.value();
  image_emission = p_input_reader->image_emission.value();
  image_tau = p_input_reader->image_tau.value();
  image_mcscat = p_input_reader->image_mcscat.value();
  image_mcscat_ave = p_input_reader->image_mcscat_ave.value();
  image_lambda_ave = p_input_reader->image_lambda_ave.value();
  image_emission_ave = p_input_reader->image_emission_ave.value();
  image_tau_int = p_input_reader->image_tau_int.value();
  image_photosphere_int = p_input_reader->image_photosphere_int.value();
  image_crossings = p_input_reader->image_crossings.value();
  if ((image_time or image_length or image_lambda or image_emission or image_tau or image_mcscat or image_mcscat_ave or image_lambda_ave
      or image_emission_ave or image_tau_int or image_photosphere_int or image_crossings)
      and not (output_format == OutputFormat::npz))
    throw BlacklightException("Only npz outputs support non-light images.");
  image_offset_time = p_radiation_integrator->image_offset_time;
  image_offset_length = p_radiation_integrator->image_offset_length;
  image_offset_lambda = p_radiation_integrator->image_offset_lambda;
  image_offset_emission = p_radiation_integrator->image_offset_emission;
  image_offset_tau = p_radiation_integrator->image_offset_tau;
  image_offset_mcscat = p_radiation_integrator->image_offset_mcscat;
  image_offset_lambda_ave = p_radiation_integrator->image_offset_lambda_ave;
  image_offset_emission_ave = p_radiation_integrator->image_offset_emission_ave;
  image_offset_tau_int = p_radiation_integrator->image_offset_tau_int;
  image_offset_photosphere_int = p_radiation_integrator->image_offset_photosphere_int;
  image_offset_crossings = p_radiation_integrator->image_offset_crossings;
  image_offset_scat_err = p_radiation_integrator->image_offset_scat_err;

  // Copy rendering parameters
  render_num_images = p_input_reader->render_num_images.value();
  if (render_num_images > 0 and output_format != OutputFormat::npz)
    throw BlacklightException("Only npz outputs support rendering.");

  // Copy slow-light parameters
  if (model_type == ModelType::simulation)
  {
    slow_light_on = p_input_reader->slow_light_on.value();
    if (slow_light_on)
      slow_offset = p_input_reader->slow_offset.value();
  }

  // Copy adaptive parameters
  adaptive_max_level = p_input_reader->adaptive_max_level.value();
  if (adaptive_max_level > 0)
  {
    if (output_format != OutputFormat::npz)
      throw BlacklightException("Only npz outputs support adaptive ray tracing.");
    adaptive_block_size = p_input_reader->adaptive_block_size.value();
  }

  // Copy metadata arrays
  if (output_format == OutputFormat::npz)
  {
    mass_msun_array.Allocate(1);
    mass_msun_array(0) = p_radiation_integrator->mass_msun;
    camera_width_array.Allocate(1);
    camera_width_array(0) = p_input_reader->camera_width.value();
    camera_dist_array.Allocate(1);
    camera_dist_array(0) = p_input_reader->camera_r.value();
    image_frequencies = p_geodesic_integrator->image_frequencies;
  }

  // Allocate space for camera data
  camera_loc = new Array<int>[adaptive_max_level+1];
  camera_pos = new Array<double>[adaptive_max_level+1];
  camera_dir = new Array<double>[adaptive_max_level+1];

  // Allocate space for image data
  image = new Array<double>[adaptive_max_level+1];
  if(opac_table){
    image_low = new Array<double>[adaptive_max_level+1];
    image_high = new Array<double>[adaptive_max_level+1];
  }
  

  // Allocate space for render data
  render = new Array<double>[adaptive_max_level+1];

  // Allocate space for adaptive data
  adaptive_num_levels_array.Allocate(1);

  // Allocate space for assembling split blocks
  split_on = p_geodesic_integrator->split_on;
  camera_num_pix_full = p_geodesic_integrator->camera_num_pix_full;
  if (split_on)
  {
    acc_block_counts.Allocate(adaptive_max_level + 1);
    acc_block_counts.Zero();
    acc_camera_loc = new Array<int>[adaptive_max_level+1];
    acc_camera_pos = new Array<double>[adaptive_max_level+1];
    acc_camera_dir = new Array<double>[adaptive_max_level+1];
    acc_image = new Array<double>[adaptive_max_level+1];
    acc_image_low = new Array<double>[adaptive_max_level+1];
    acc_image_high = new Array<double>[adaptive_max_level+1];
    acc_render = new Array<double>[adaptive_max_level+1];
    std::size_t num_levels = static_cast<std::size_t>(adaptive_max_level + 1);
    buf_camera_loc.resize(num_levels);
    buf_camera_pos.resize(num_levels);
    buf_camera_dir.resize(num_levels);
    buf_image.resize(num_levels);
    buf_image_low.resize(num_levels);
    buf_image_high.resize(num_levels);
    buf_render.resize(num_levels);
  }
}

//--------------------------------------------------------------------------------------------------

// Output writer destructor
OutputWriter::~OutputWriter()
{
  for (int level = 0; level <= adaptive_max_level; level++)
  {
    camera_loc[level].Deallocate();
    camera_pos[level].Deallocate();
    camera_dir[level].Deallocate();
    image[level].Deallocate();
    render[level].Deallocate();
  }
  delete[] camera_loc;
  delete[] camera_pos;
  delete[] camera_dir;
  delete[] image;
  if(opac_table){
    delete[] image_low;
    delete[] image_high;
  }
  delete[] render;
  if (split_on)
  {
    ResetSplitAccumulation();
    delete[] acc_camera_loc;
    delete[] acc_camera_pos;
    delete[] acc_camera_dir;
    delete[] acc_image;
    delete[] acc_image_low;
    delete[] acc_image_high;
    delete[] acc_render;
  }
}

//--------------------------------------------------------------------------------------------------

// Output writer write function
// Inputs:
//   snapshot: index (starting at 0) of which snapshot is about to be written
// Outputs: (none)
// Notes:
//   Opens and closes stream for reading.
void OutputWriter::Write(int snapshot)
{
  // Select data source: integrators directly, or whole-image arrays assembled from split blocks
  const Array<int> *src_camera_loc = p_geodesic_integrator->camera_loc;
  const Array<double> *src_camera_pos = p_geodesic_integrator->camera_pos;
  const Array<double> *src_camera_dir = p_geodesic_integrator->camera_dir;
  const Array<double> *src_image = p_radiation_integrator->image;
  const Array<double> *src_image_low = p_radiation_integrator->image_low;
  const Array<double> *src_image_high = p_radiation_integrator->image_high;
  const Array<double> *src_render = p_radiation_integrator->render;
  if (split_on)
  {
    for (int level = 1; level <= acc_num_levels; level++)
    {
      std::size_t l = static_cast<std::size_t>(level);
      buf_camera_loc[l].Assemble(acc_camera_loc[level]);
      buf_camera_pos[l].Assemble(acc_camera_pos[level]);
      buf_camera_dir[l].Assemble(acc_camera_dir[level]);
      buf_image[l].Assemble(acc_image[level]);
      buf_image_low[l].Assemble(acc_image_low[level]);
      buf_image_high[l].Assemble(acc_image_high[level]);
      buf_render[l].Assemble(acc_render[level]);
    }
    src_camera_loc = acc_camera_loc;
    src_camera_pos = acc_camera_pos;
    src_camera_dir = acc_camera_dir;
    src_image = acc_image;
    src_image_low = acc_image_low;
    src_image_high = acc_image_high;
    src_render = acc_render;
  }

  // Copy adaptive data
  adaptive_num_levels_array(0) =
      split_on ? acc_num_levels : p_radiation_integrator->adaptive_num_levels;
  if (adaptive_max_level > 0)
  {
    block_counts_array.Allocate(adaptive_num_levels_array(0) + 1);
    if (split_on)
    {
      int linear_root_blocks = camera_resolution / adaptive_block_size;
      block_counts_array(0) = linear_root_blocks * linear_root_blocks;
      for (int level = 1; level <= adaptive_num_levels_array(0); level++)
        block_counts_array(level) = acc_block_counts(level);
    }
    else
    {
      block_counts_array(0) = p_radiation_integrator->block_counts[0];
      for (int level = 1; level <= adaptive_num_levels_array(0); level++)
        block_counts_array(level) = p_radiation_integrator->block_counts[level];
    }
  }

  // Make shallow copies of camera data, reshaping the arrays
  for (int level = 1; level <= adaptive_num_levels_array(0); level++)
    camera_loc[level] = src_camera_loc[level];
  if (output_format == OutputFormat::npz and output_camera and camera_type == Camera::plane)
  {
    camera_pos[0] = src_camera_pos[0];
    camera_pos[0].n3 = camera_resolution;
    camera_pos[0].n2 = camera_resolution;
    for (int level = 1; level <= adaptive_num_levels_array(0); level++)
    {
      camera_pos[level] = src_camera_pos[level];
      camera_pos[level].n4 = block_counts_array(level);
      camera_pos[level].n3 = adaptive_block_size;
      camera_pos[level].n2 = adaptive_block_size;
    }
  }
  if (output_format == OutputFormat::npz and output_camera and camera_type == Camera::pinhole)
  {
    camera_dir[0] = src_camera_dir[0];
    camera_dir[0].n3 = camera_resolution;
    camera_dir[0].n2 = camera_resolution;
    for (int level = 1; level <= adaptive_num_levels_array(0); level++)
    {
      camera_dir[level] = src_camera_dir[level];
      camera_dir[level].n4 = block_counts_array(level);
      camera_dir[level].n3 = adaptive_block_size;
      camera_dir[level].n2 = adaptive_block_size;
    }
  }

  // Make shallow copies of image data, reshaping the arrays
  if (image_light or image_time or image_length or image_lambda or image_emission or image_tau or image_mcscat
      or image_mcscat_ave or image_lambda_ave or image_emission_ave or image_tau_int or image_photosphere_int or image_crossings)
  {
    image[0] = src_image[0];
    image[0].n3 = image[0].n2;
    image[0].n2 = camera_resolution;
    image[0].n1 = camera_resolution;
    for (int level = 1; level <= adaptive_num_levels_array(0); level++)
    {
      image[level] = src_image[level];
      image[level].n4 = image[level].n2;
      image[level].n3 = block_counts_array(level);
      image[level].n2 = adaptive_block_size;
      image[level].n1 = adaptive_block_size;
    }
    if(opac_table){
      image_low[0] = src_image_low[0];
      image_low[0].n3 = image_low[0].n2;
      image_low[0].n2 = camera_resolution;
      image_low[0].n1 = camera_resolution;
      for (int level = 1; level <= adaptive_num_levels_array(0); level++)
      {
        image_low[level] = src_image_low[level];
        image_low[level].n4 = image_low[level].n2;
        image_low[level].n3 = block_counts_array(level);
        image_low[level].n2 = adaptive_block_size;
        image_low[level].n1 = adaptive_block_size;
      }

      image_high[0] = src_image_high[0];
      image_high[0].n3 = image_high[0].n2;
      image_high[0].n2 = camera_resolution;
      image_high[0].n1 = camera_resolution;
      for (int level = 1; level <= adaptive_num_levels_array(0); level++)
      {
        image_high[level] = src_image_high[level];
        image_high[level].n4 = image_high[level].n2;
        image_high[level].n3 = block_counts_array(level);
        image_high[level].n2 = adaptive_block_size;
        image_high[level].n1 = adaptive_block_size;
      }
    }
  }

  // Make shallow copies of render data, reshaping the arrays
  if (render_num_images > 0)
  {
    render[0] = src_render[0];
    render[0].n4 = render[0].n3;
    render[0].n3 = render[0].n2;
    render[0].n2 = camera_resolution;
    render[0].n1 = camera_resolution;
    for (int level = 1; level <= adaptive_num_levels_array(0); level++)
    {
      render[level] = src_render[level];
      render[level].n5 = render[level].n3;
      render[level].n4 = render[level].n2;
      render[level].n3 = block_counts_array(level);
      render[level].n2 = adaptive_block_size;
      render[level].n1 = adaptive_block_size;
    }
  }

  // Open output file
  std::string output_file_formatted = output_file;
  if (model_type == ModelType::simulation and simulation_multiple)
  {
    int file_number = snapshot + (slow_light_on ? slow_offset : simulation_start);
    output_file_formatted = FormatFilename(file_number);
  }
  std::string output_file_open = output_file_formatted;
  if (split_on)
    output_file_open += ".tmp";
  p_output_stream =
      new std::ofstream(output_file_open, std::ios_base::out | std::ios_base::binary);
  if (not p_output_stream->is_open())
    throw BlacklightException("Could not open output file.");

  // Write image data based on desired file format
  if (output_format == OutputFormat::npz)
    WriteNpz();
  else if (output_format == OutputFormat::npy)
    WriteNpy();
  else if (output_format == OutputFormat::raw)
    WriteRaw();

  // Close output file
  delete p_output_stream;

  // Replace previous (partial) output in one step, so readers never see a half-written file
  if (split_on and std::rename(output_file_open.c_str(), output_file_formatted.c_str()) != 0)
    throw BlacklightException("Could not move temporary output file into place.");

  // Free memory
  block_counts_array.Deallocate();
  if (split_on)
    for (int level = 1; level <= adaptive_max_level; level++)
    {
      acc_camera_loc[level].Deallocate();
      acc_camera_pos[level].Deallocate();
      acc_camera_dir[level].Deallocate();
      acc_image[level].Deallocate();
      acc_image_low[level].Deallocate();
      acc_image_high[level].Deallocate();
      acc_render[level].Deallocate();
    }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to construct filename formatted with file number
// Inputs:
//   file_number: number of output file to construct
// Outputs:
//   returned_value: string containing formatted filename
std::string OutputWriter::FormatFilename(int file_number)
{
  // Locate braces
  std::string::size_type output_pos_open = output_file.find_first_of('{');
  if (output_pos_open == std::string::npos)
    throw BlacklightException("Invalid output_file for multiple runs.");
  std::string::size_type output_pos_close = output_file.find_first_of('}', output_pos_open);
  if (output_pos_close == std::string::npos)
    throw BlacklightException("Invalid output_file for multiple runs.");

  // Parse integer format string
  if (output_file[output_pos_close-1] != 'd')
    throw BlacklightException("Invalid output_file for multiple runs.");
  int output_field_length = 0;
  if (output_pos_close - output_pos_open > 2)
    output_field_length = std::stoi(output_file.substr(output_pos_open + 1,
        output_pos_close - output_pos_open - 2));
  int file_number_length = std::snprintf(nullptr, 0, "%d", file_number);
  if (file_number_length < 0)
    throw BlacklightException("Could not format file name.");
  int num_zeros = 0;
  if (file_number_length < output_field_length)
    num_zeros = output_field_length - file_number_length;

  // Create filename
  std::ostringstream output_filename;
  output_filename << output_file.substr(0, output_pos_open);
  for (int n = 0; n < num_zeros; n++)
    output_filename << "0";
  output_filename << file_number;
  output_filename << output_file.substr(output_pos_close + 1);
  std::string output_file_formatted = output_filename.str();
  return output_file_formatted;
}

//--------------------------------------------------------------------------------------------------

// Function for discarding assembled split-block data
// Inputs: (none)
// Outputs: (none)
// Notes:
//   Called before the first split block of each snapshot.
void OutputWriter::ResetSplitAccumulation()
{
  for (int level = 0; level <= adaptive_max_level; level++)
  {
    acc_camera_loc[level].Deallocate();
    acc_camera_pos[level].Deallocate();
    acc_camera_dir[level].Deallocate();
    acc_image[level].Deallocate();
    acc_image_low[level].Deallocate();
    acc_image_high[level].Deallocate();
    acc_render[level].Deallocate();
    std::size_t l = static_cast<std::size_t>(level);
    buf_camera_loc[l].Clear();
    buf_camera_pos[l].Clear();
    buf_camera_dir[l].Clear();
    buf_image[l].Clear();
    buf_image_low[l].Clear();
    buf_image_high[l].Clear();
    buf_render[l].Clear();
  }
  acc_block_counts.Zero();
  acc_num_levels = 0;
  return;
}

//--------------------------------------------------------------------------------------------------

// Function for adding most recently integrated split block to whole-image arrays
// Inputs: (none)
// Outputs: (none)
// Notes:
//   Assumes RadiationIntegrator::Integrate() has completed all adaptive levels for this block.
//   Root-level data are copied into place in whole-image arrays, which are NaN wherever no block
//       has been computed yet.
//   Refined-level data are appended to buffers (assembled at write time), keeping camera_loc in
//       whole-image block coordinates, so the final output has the same layout as an unsplit run
//       (though blocks within a level may be in a different order).
void OutputWriter::AccumulateSplitBlock()
{
  // Extract block location
  const int res = camera_resolution;
  const int split_res = p_geodesic_integrator->split_resolution;
  const int u0 = p_geodesic_integrator->split_pix_u0;
  const int v0 = p_geodesic_integrator->split_pix_v0;
  const int num_full = camera_num_pix_full;

  // Copy root-level data into place
  ScatterRootPixels(acc_image[0], p_radiation_integrator->image[0], true, num_full, res,
      split_res, u0, v0);
  ScatterRootPixels(acc_image_low[0], p_radiation_integrator->image_low[0], true, num_full, res,
      split_res, u0, v0);
  ScatterRootPixels(acc_image_high[0], p_radiation_integrator->image_high[0], true, num_full, res,
      split_res, u0, v0);
  ScatterRootPixels(acc_render[0], p_radiation_integrator->render[0], true, num_full, res,
      split_res, u0, v0);
  if (output_format == OutputFormat::npz and output_camera)
  {
    ScatterRootPixels(acc_camera_pos[0], p_geodesic_integrator->camera_pos[0], false, num_full,
        res, split_res, u0, v0);
    ScatterRootPixels(acc_camera_dir[0], p_geodesic_integrator->camera_dir[0], false, num_full,
        res, split_res, u0, v0);
  }

  // Append refined-level data
  int num_levels = p_radiation_integrator->adaptive_num_levels;
  for (int level = 1; level <= num_levels; level++)
  {
    if (p_radiation_integrator->block_counts[level] <= 0)
      continue;
    std::size_t l = static_cast<std::size_t>(level);
    acc_block_counts(level) += p_radiation_integrator->block_counts[level];
    buf_camera_loc[l].Append(p_geodesic_integrator->camera_loc[level], false);
    buf_image[l].Append(p_radiation_integrator->image[level], true);
    buf_image_low[l].Append(p_radiation_integrator->image_low[level], true);
    buf_image_high[l].Append(p_radiation_integrator->image_high[level], true);
    buf_render[l].Append(p_radiation_integrator->render[level], true);
    if (output_format == OutputFormat::npz and output_camera)
    {
      buf_camera_pos[l].Append(p_geodesic_integrator->camera_pos[level], false);
      buf_camera_dir[l].Append(p_geodesic_integrator->camera_dir[level], false);
    }
    if (level > acc_num_levels)
      acc_num_levels = level;
  }
  return;
}
