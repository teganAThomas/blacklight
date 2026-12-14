// Blacklight simulation reader - HDF5 interface for reading metadata

// C++ headers
#include <cstring>  // memcpy, size_t
#include <fstream>  // ifstream
#include <ios>      // streamoff, streamsize
#include <string>   // getline, string
#include <utility>  // pair
#include <vector>   // vector

// Blacklight headers
#include "simulation_reader.hpp"
#include "../utils/exceptions.hpp"  // BlacklightException

//--------------------------------------------------------------------------------------------------

// Function to locate HDF5 header address for dataset with given path
// Inputs:
//   name: null-terminated name of dataset, possibly including intermediate slashes, excluding
//       leading slash
// Outputs:
//   returned value: address within file of header
// Notes:
//   Assumes root_object_header_address set, and root group information set by
//       ReadHDF5RootObjectHeader().
//   Changes stream pointer.
unsigned long int SimulationReader::ReadHDF5DatasetHeaderAddress(const char *name)
{
  std::string path(name);
  unsigned long int group_address = root_object_header_address;
  std::string::size_type start = 0;
  while (true)
  {
    std::string::size_type slash_pos = path.find('/', start);
    std::string component = path.substr(start,
        slash_pos == std::string::npos ? std::string::npos : slash_pos - start);
    unsigned long int object_address = FindHDF5Link(group_address, component);
    if (slash_pos == std::string::npos)
      return object_address;
    group_address = object_address;
    start = slash_pos + 1;
  }
}

//--------------------------------------------------------------------------------------------------

// Function to find object linked from group by name
// Inputs:
//   group_address: object header address of group
//   name: name of link (no slashes)
// Outputs:
//   returned value: object header address of linked object
// Notes:
//   Handles old-style groups (symbol table) and new-style groups (compact or dense links).
//   Changes stream pointer.
unsigned long int SimulationReader::FindHDF5Link(unsigned long int group_address, const std::string &name)
{
  // Use cached information for root group with symbol table
  unsigned long int object_address = hdf5_undefined_address;
  if (group_address == root_object_header_address and root_has_symbol_table)
    object_address = SearchHDF5SymbolTable(name, root_btree_address, root_data_segment_address);

  // Otherwise inspect group header
  else
  {
    std::vector<HDF5Message> messages;
    ReadHDF5ObjectHeaderMessages(group_address, messages);
    bool symbol_table_found = false;
    for (const HDF5Message &message : messages)
      if (message.type == 17 and message.data.size() >= 16)
      {
        unsigned long int btree_address, heap_address;
        std::memcpy(&btree_address, message.data.data(), 8);
        std::memcpy(&heap_address, message.data.data() + 8, 8);
        object_address =
            SearchHDF5SymbolTable(name, btree_address, ReadHDF5Heap(heap_address));
        symbol_table_found = true;
        break;
      }
    if (not symbol_table_found)
    {
      std::vector<std::pair<std::string, unsigned long int>> links;
      ReadHDF5Links(messages, links);
      for (const std::pair<std::string, unsigned long int> &link : links)
        if (link.first == name)
        {
          object_address = link.second;
          break;
        }
    }
  }

  // Report failure to find named object
  if (object_address == hdf5_undefined_address)
    throw BlacklightException(("Could not find HDF5 dataset \"" + name + "\" in file.").c_str());
  return object_address;
}

//--------------------------------------------------------------------------------------------------

// Function to search old-style HDF5 group symbol table for name
// Inputs:
//   name: name of link (no slashes)
//   btree_address: address of group B-tree node
//   data_segment_address: address of data segment in local name heap of group
// Outputs:
//   returned value: address of object header, or hdf5_undefined_address if not found
// Notes:
//   Changes stream pointer.
//   Must have B-tree version 1.
//   Must have size of offsets 8.
//   Must be run on little-endian machine.
unsigned long int SimulationReader::SearchHDF5SymbolTable(const std::string &name,
    unsigned long int btree_address, unsigned long int data_segment_address)
{
  // Read B-tree node header: signature, type, level, number of children, sibling addresses
  std::vector<unsigned char> buffer;
  ReadHDF5Bytes(btree_address, 24, buffer);
  const unsigned char expected_tree_signature[] = {'T', 'R', 'E', 'E'};
  if (std::memcmp(buffer.data(), expected_tree_signature, 4) != 0)
    throw BlacklightException("Unexpected HDF5 B-tree signature.");
  if (buffer[4] != 0)
    throw BlacklightException("Unexpected HDF5 node type.");
  unsigned char node_level = buffer[5];
  unsigned short int num_children;
  std::memcpy(&num_children, buffer.data() + 6, 2);

  // Read keys and children (key 0, child 0, key 1, ..., child n-1, key n)
  std::vector<unsigned char> children;
  ReadHDF5Bytes(btree_address + 24, 16 * static_cast<std::size_t>(num_children) + 8, children);

  // Go through children
  for (std::size_t n_child = 0; n_child < num_children; n_child++)
  {
    unsigned long int child_address;
    std::memcpy(&child_address, children.data() + 16 * n_child + 8, 8);

    // Descend into internal nodes
    if (node_level > 0)
    {
      unsigned long int object_address =
          SearchHDF5SymbolTable(name, child_address, data_segment_address);
      if (object_address != hdf5_undefined_address)
        return object_address;
      continue;
    }

    // Check symbol table node signature and version
    ReadHDF5Bytes(child_address, 8, buffer);
    const unsigned char expected_symbol_table_signature[] = {'S', 'N', 'O', 'D'};
    if (std::memcmp(buffer.data(), expected_symbol_table_signature, 4) != 0)
      throw BlacklightException("Unexpected HDF5 symbol table node signature.");
    if (buffer[4] != 1)
      throw BlacklightException("Unexpected HDF5 symbol table node version.");
    unsigned short int num_symbols;
    std::memcpy(&num_symbols, buffer.data() + 6, 2);

    // Go through symbols: link name offset (8), object header address (8), cache type (4),
    //     reserved (4), scratch pad (16)
    std::vector<unsigned char> symbols;
    ReadHDF5Bytes(child_address + 8, 40 * static_cast<std::size_t>(num_symbols), symbols);
    for (std::size_t n_symbol = 0; n_symbol < num_symbols; n_symbol++)
    {
      unsigned long int link_name_offset, object_header_address;
      std::memcpy(&link_name_offset, symbols.data() + 40 * n_symbol, 8);
      std::memcpy(&object_header_address, symbols.data() + 40 * n_symbol + 8, 8);
      data_stream.clear();
      data_stream.seekg(static_cast<std::streamoff>(data_segment_address + link_name_offset));
      std::string local_name;
      std::getline(data_stream, local_name, '\0');
      if (local_name == name)
        return object_header_address;
    }
  }
  return hdf5_undefined_address;
}

//--------------------------------------------------------------------------------------------------

// Function to read HDF5 data object header
// Inputs:
//   data_object_header_address: offset where header is located
// Outputs:
//   *p_datatype_raw: raw datatype description
//   *p_dataspace_raw: raw dataspace description
//   *p_data_raw: raw data
// Notes:
//   Changes stream pointer.
//   Must not have shared datatype, dataspace, or layout messages.
//   Must have data layout message version 3 or 4, with contiguous or compact layout.
//   Must have size of offsets 8.
//   Must be run on little-endian machine.
void SimulationReader::ReadHDF5DataObjectHeader(unsigned long int data_object_header_address,
    unsigned char **p_datatype_raw, unsigned char **p_dataspace_raw, unsigned char **p_data_raw)
{
  // Go through messages
  std::vector<HDF5Message> messages;
  ReadHDF5ObjectHeaderMessages(data_object_header_address, messages);
  const HDF5Message *p_datatype = nullptr;
  const HDF5Message *p_dataspace = nullptr;
  const HDF5Message *p_layout = nullptr;
  for (const HDF5Message &message : messages)
  {
    const HDF5Message **pp_target;
    if (message.type == 3)
      pp_target = &p_datatype;
    else if (message.type == 1)
      pp_target = &p_dataspace;
    else if (message.type == 8)
      pp_target = &p_layout;
    else
      continue;
    if (message.flags & 0b00000010)
      throw BlacklightException("Shared HDF5 dataset header messages not supported.");
    if (*pp_target != nullptr)
      throw BlacklightException("Too many HDF5 datatypes, dataspaces, or layouts for dataset.");
    *pp_target = &message;
  }

  // Check that appropriate messages were found
  if (p_datatype == nullptr or p_dataspace == nullptr or p_layout == nullptr)
    throw BlacklightException("Could not find needed dataset properties.");

  // Copy datatype and dataspace
  *p_datatype_raw = new unsigned char[p_datatype->data.size()];
  std::memcpy(*p_datatype_raw, p_datatype->data.data(), p_datatype->data.size());
  *p_dataspace_raw = new unsigned char[p_dataspace->data.size()];
  std::memcpy(*p_dataspace_raw, p_dataspace->data.data(), p_dataspace->data.size());

  // Check layout version and class
  const std::vector<unsigned char> &layout = p_layout->data;
  if (layout.size() < 2 or (layout[0] != 3 and layout[0] != 4))
    throw BlacklightException("Unexpected HDF5 data layout message version.");

  // Copy compact data
  if (layout[1] == 0)
  {
    unsigned short int data_size = 0;
    if (layout.size() >= 4)
      std::memcpy(&data_size, layout.data() + 2, 2);
    if (layout.size() < 4 + static_cast<std::size_t>(data_size))
      throw BlacklightException("Unexpected HDF5 data layout message size.");
    *p_data_raw = new unsigned char[data_size];
    std::memcpy(*p_data_raw, layout.data() + 4, data_size);
    return;
  }

  // Read contiguous data
  if (layout[1] != 1)
    throw BlacklightException("Unexpected HDF5 data layout class (must be contiguous or compact).");
  if (layout.size() < 18)
    throw BlacklightException("Unexpected HDF5 data layout message size.");
  unsigned long int data_address, data_size;
  std::memcpy(&data_address, layout.data() + 2, 8);
  std::memcpy(&data_size, layout.data() + 10, 8);
  if (data_address == hdf5_undefined_address)
    throw BlacklightException("HDF5 dataset has no data written.");
  *p_data_raw = new unsigned char[data_size];
  data_stream.clear();
  data_stream.seekg(static_cast<std::streamoff>(data_address));
  data_stream.read(reinterpret_cast<char *>(*p_data_raw), static_cast<std::streamsize>(data_size));
  if (not data_stream)
    throw BlacklightException("Unexpected end of HDF5 file.");
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read dimensions from raw HDF5 dataspace
// Inputs:
//   dataspace_raw: raw dataspace description
// Outputs:
//   *p_dims: newly allocated and initialized array of dimensions
//   *p_num_dims: number of dimensions
// Notes:
//   Must not have permutation indices.
//   Must be run on little-endian machine.
void SimulationReader::ReadHDF5DataspaceDims(const unsigned char *dataspace_raw,
    unsigned long int **p_dims, int *p_num_dims)
{
  // Read and check metadata (version 1 has 5 reserved bytes, version 2 has 1-byte type)
  int offset = 0;
  unsigned char version = dataspace_raw[offset++];
  if (version != 1 and version != 2)
    throw BlacklightException("Unexpected HDF5 dataspace version.");
  *p_num_dims = dataspace_raw[offset++];
  unsigned char flags = dataspace_raw[offset++];
  if (version == 1 and flags & 0b00000010)
    throw BlacklightException("Unexpected HDF5 dataspace permutation indices.");
  offset += version == 1 ? 5 : 1;

  // Allocate and extract dimensions
  if (*p_num_dims > 0)
  {
    *p_dims = new unsigned long int[*p_num_dims];
    std::memcpy(*p_dims, dataspace_raw + offset, static_cast<std::size_t>(8 * (*p_num_dims)));
  }
  else
    *p_dims = nullptr;
  return;
}
