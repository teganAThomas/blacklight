// Blacklight output writer header

#ifndef OUTPUT_WRITER_H_
#define OUTPUT_WRITER_H_

// C++ headers
#include <cstddef>  // size_t
#include <cstdint>  // uint8_t, uint32_t
#include <fstream>  // ofstream
#include <string>   // string
#include <vector>   // vector

// Blacklight headers
#include "../blacklight.hpp"                                 // enums
#include "../geodesic_integrator/geodesic_integrator.hpp"    // GeodesicIntegrator
#include "../input_reader/input_reader.hpp"                  // InputReader
#include "../radiation_integrator/radiation_integrator.hpp"  // RadiationIntegrator
#include "../utils/array.hpp"                                // Array

//--------------------------------------------------------------------------------------------------

// Growable buffer for refined-level data from split blocks
// Notes:
//   Stores values pixel-major (all values for pixel 0, then pixel 1, ...), so appending a block is
//       an amortized O(size of block) operation; Assemble() rearranges into the layout the output
//       functions expect.
template<typename type> struct PixelBuffer
{
  std::vector<type> data;
  int n5 = 1, n4 = 1, n3 = 1, n2 = 1, n1 = 1;  // shape of appended arrays, besides pixel dimension
  bool pixels_innermost = true;                // pixel is last (true) or first (false) dimension
  long int num_pix = 0;
  void Append(const Array<type> &src, bool pixels_innermost_);
  void Assemble(Array<type> &dest) const;
  void Clear();
};

//--------------------------------------------------------------------------------------------------

// Output reader
struct OutputWriter
{
  // Constructors and destructor
  OutputWriter(const InputReader *p_input_reader_, const GeodesicIntegrator *p_geodesic_integrator_,
      const RadiationIntegrator *p_radiation_integrator_);
  OutputWriter(const OutputWriter &source) = delete;
  OutputWriter &operator=(const OutputWriter &source) = delete;
  ~OutputWriter();

  // Pointers to other objects
  const InputReader *p_input_reader;
  const GeodesicIntegrator *p_geodesic_integrator;
  const RadiationIntegrator *p_radiation_integrator;

  // Input data - general
  ModelType model_type;

  // Input data - output parameters
  OutputFormat output_format;
  std::string output_file;
  bool output_camera;

  // Input data - simulation parameters
  bool simulation_multiple;
  int simulation_start;

  // Input data - camera parameters
  Camera camera_type;
  int camera_resolution;

  bool mc_error;

  // Input data - image parameters
  bool image_light;
  int image_num_frequencies;
  bool image_polarization;
  bool image_time;
  bool image_length;
  bool image_lambda;
  bool image_emission;
  bool image_tau;
  bool image_mcscat;
  bool image_mcscat_ave;
  bool image_lambda_ave;
  bool image_emission_ave;
  bool image_tau_int;
  bool image_photosphere_int;
  bool image_crossings;
  bool opac_table;
  int image_offset_time;
  int image_offset_length;
  int image_offset_lambda;
  int image_offset_emission;
  int image_offset_tau;
  int image_offset_mcscat;
  int image_offset_mcscat_ave;
  int image_offset_mcscat_ave_weight;
  int image_offset_lambda_ave;
  int image_offset_emission_ave;
  int image_offset_tau_int;
  int image_offset_photosphere_int;
  int image_offset_crossings;
  int image_offset_scat_err;

  // Input data - rendering parameters
  int render_num_images;

  // Input data - slow-light parameters
  bool slow_light_on;
  int slow_offset;

  // Input data - adaptive parameters
  int adaptive_max_level;
  int adaptive_block_size;

  // File data
  std::ofstream *p_output_stream;

  // Metadata
  Array<double> mass_msun_array;
  Array<double> camera_width_array;
  Array<double> camera_dist_array;
  Array<double> image_frequencies;

  // Camera data
  Array<int> *camera_loc = nullptr;
  Array<double> *camera_pos = nullptr;
  Array<double> *camera_dir = nullptr;

  // Image data
  Array<double> *image = nullptr;
  Array<double> *image_low = nullptr;
  Array<double> *image_high = nullptr;

  // Render data
  Array<double> *render = nullptr;

  // Adaptive data
  Array<int> adaptive_num_levels_array;
  Array<int> block_counts_array;

  // Split data: whole-image arrays assembled from blocks processed one at a time
  // Root level is copied straight into acc_* arrays; refined levels are appended to buf_* buffers,
  //     which are assembled into acc_* arrays only while writing.
  bool split_on;
  int camera_num_pix_full;
  int acc_num_levels = 0;
  Array<int> acc_block_counts;
  std::vector<PixelBuffer<int>> buf_camera_loc;
  std::vector<PixelBuffer<double>> buf_camera_pos, buf_camera_dir, buf_image, buf_image_low,
      buf_image_high, buf_render;
  Array<int> *acc_camera_loc = nullptr;
  Array<double> *acc_camera_pos = nullptr;
  Array<double> *acc_camera_dir = nullptr;
  Array<double> *acc_image = nullptr;
  Array<double> *acc_image_low = nullptr;
  Array<double> *acc_image_high = nullptr;
  Array<double> *acc_render = nullptr;

  // Name data
  const char *cell_names[CellValues::num_cell_values] =
      {"rho", "n_e", "p_gas", "Theta_e", "B", "sigma", "beta_inverse"};

  // External functions
  void Write(int snapshot);
  void ResetSplitAccumulation();
  void AccumulateSplitBlock();

  // Internal functions - output_writer.cpp
  std::string FormatFilename(int file_number);

  // Internal functions - raw_format.cpp
  void WriteRaw();

  // Internal functions - numpy_format.cpp
  void WriteNpy();
  void WriteNpz();
  std::size_t GenerateNpyFromArray(const Array<double> &array, int num_dims, uint8_t **p_buffer);
  std::size_t GenerateNpyFromArray(const Array<int> &array, int num_dims, uint8_t **p_buffer);

  // Internal functions - zip_format.cpp
  std::size_t GenerateZIPLocalFileHeader(const uint8_t *record, std::size_t record_length,
      const char *record_name, uint8_t **p_buffer);
  std::size_t GenerateZIPCentralDirectoryHeader(const uint8_t *local_header,
      std::size_t local_header_offset, uint8_t **p_buffer);
  std::size_t GenerateZIPEndOfCentralDirectoryRecord(std::size_t central_directory_offset,
      std::size_t central_directory_length, int num_central_directory_entries, uint8_t **p_buffer);
  uint32_t CalculateCRC32(const uint8_t *message, std::size_t message_length);
};

#endif
