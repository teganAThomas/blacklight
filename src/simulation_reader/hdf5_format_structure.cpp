// Blacklight simulation reader - HDF5 general structure interface

// C++ headers
#include <cstddef>  // size_t
#include <cstring>  // memcpy
#include <fstream>  // ifstream
#include <ios>      // streamoff, streamsize
#include <string>   // string
#include <utility>  // move, pair
#include <vector>   // vector

// Blacklight headers
#include "simulation_reader.hpp"
#include "../blacklight.hpp"        // enums
#include "../utils/array.hpp"       // Array
#include "../utils/exceptions.hpp"  // BlacklightException

//--------------------------------------------------------------------------------------------------

// Local helpers
namespace
{
  // Read little-endian unsigned integer of given width (at most 8 bytes)
  unsigned long int ReadLE(const unsigned char *p, std::size_t num_bytes)
  {
    unsigned long int val = 0;
    for (std::size_t n = num_bytes; n > 0; n--)
      val = (val << 8) | static_cast<unsigned long int>(p[n - 1]);
    return val;
  }

  // Floor of base-2 logarithm (-1 for 0)
  int Log2Floor(unsigned long int val)
  {
    int result = -1;
    while (val > 0)
    {
      val >>= 1;
      result++;
    }
    return result;
  }

  // Number of bytes needed to encode a value (matches H5VM_limit_enc_size)
  std::size_t LimitEncSize(unsigned long int val)
  {
    return static_cast<std::size_t>(Log2Floor(val) / 8 + 1);
  }

  // Check 4-character signature
  bool SignatureMatches(const unsigned char *p, const char *signature)
  {
    return std::memcmp(p, signature, 4) == 0;
  }
}

//--------------------------------------------------------------------------------------------------

// Function to read raw bytes from file
// Inputs:
//   address: global address of first byte
//   num_bytes: number of bytes to read
// Outputs:
//   buffer: resized and filled
// Notes:
//   Changes stream pointer.
//   Throws rather than returning partial data if the end of the file is reached.
void SimulationReader::ReadHDF5Bytes(unsigned long int address, std::size_t num_bytes,
    std::vector<unsigned char> &buffer)
{
  buffer.resize(num_bytes);
  data_stream.clear();
  data_stream.seekg(static_cast<std::streamoff>(address));
  data_stream.read(reinterpret_cast<char *>(buffer.data()),
      static_cast<std::streamsize>(num_bytes));
  if (not data_stream or static_cast<std::size_t>(data_stream.gcount()) != num_bytes)
    throw BlacklightException("Unexpected end of HDF5 file.");
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read HDF5 superblock
// Inputs: (none)
// Outputs: (none)
// Notes:
//   Sets root_object_header_address.
//   For superblock versions 0 and 1, also sets root_btree_address, root_name_heap_address, and
//       root_has_symbol_table if the root symbol table entry caches them.
//   Changes stream pointer.
//   Does not allow for superblock to be anywhere but beginning of file.
//   Must have superblock version 0, 1, 2, or 3.
//   Must have size of offsets 8.
//   Must have size of lengths 8.
void SimulationReader::ReadHDF5Superblock()
{
  // Check format signature
  data_stream.clear();
  data_stream.seekg(0);
  const unsigned char expected_signature[] = {0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a};
  for (int n = 0; n < 8; n++)
    if (data_stream.get() != expected_signature[n])
      throw BlacklightException("Unexpected HDF5 format signature.");

  // Check superblock version
  root_has_symbol_table = false;
  int superblock_vers = data_stream.get();
  if (superblock_vers == 2 or superblock_vers == 3)
  {
    ReadHDF5SuperblockVers2();
    return;
  }
  if (superblock_vers != 0 and superblock_vers != 1)
    throw BlacklightException("Unexpected HDF5 superblock version.");

  // Check other version numbers
  if (data_stream.get() != 0)
    throw BlacklightException("Unexpected HDF5 file free space storage version.");
  if (data_stream.get() != 0)
    throw BlacklightException("Unexpected HDF5 root group symbol table entry version.");
  data_stream.ignore(1);
  if (data_stream.get() != 0)
    throw BlacklightException("Unexpected HDF5 shared header message format version.");

  // Check sizes
  if (data_stream.get() != 8)
    throw BlacklightException("Unexpected HDF5 size of offsets.");
  if (data_stream.get() != 8)
    throw BlacklightException("Unexpected HDF5 size of lengths.");
  data_stream.ignore(1);

  // Skip checking tree parameters and consistency flags
  data_stream.ignore(2 * 2 + 4);

  // Skip indexed storage internal node K and reserved bytes for superblock version 1
  if (superblock_vers == 1)
    data_stream.ignore(2 * 2);

  // Skip checking addresses
  data_stream.ignore(4 * 8);

  // Read root group symbol table entry
  ReadHDF5RootGroupSymbolTableEntry();
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read remainder of HDF5 superblock for versions 2 and 3
// Inputs: (none)
// Outputs: (none)
// Notes:
//   Sets root_object_header_address.
//   Assumes stream pointer is just after superblock version byte.
//   Must have size of offsets 8.
//   Must have size of lengths 8.
//   Must be run on little-endian machine.
void SimulationReader::ReadHDF5SuperblockVers2()
{
  // Check sizes
  if (data_stream.get() != 8)
    throw BlacklightException("Unexpected HDF5 size of offsets.");
  if (data_stream.get() != 8)
    throw BlacklightException("Unexpected HDF5 size of lengths.");

  // Skip consistency flags
  data_stream.ignore(1);

  // Skip base address, superblock extension address, and end of file address
  data_stream.ignore(3 * 8);

  // Read root group object header address
  data_stream.read(reinterpret_cast<char *>(&root_object_header_address), 8);
  if (not data_stream)
    throw BlacklightException("Unexpected end of HDF5 file.");
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read HDF5 root group symbol table entry
// Inputs: (none)
// Outputs: (none)
// Notes:
//   Sets root_object_header_address.
//   Sets root_btree_address, root_name_heap_address, and root_has_symbol_table if cached.
//   Assumes stream pointer is already set.
//   Must have size of offsets 8.
//   Must be run on little-endian machine.
void SimulationReader::ReadHDF5RootGroupSymbolTableEntry()
{
  // Skip reading link name offset
  data_stream.ignore(8);

  // Read object header address
  data_stream.read(reinterpret_cast<char *>(&root_object_header_address), 8);

  // Check cache type
  unsigned int cache_type = 0;
  data_stream.read(reinterpret_cast<char *>(&cache_type), 4);
  data_stream.ignore(4);
  if (not data_stream)
    throw BlacklightException("Unexpected end of HDF5 file.");

  // Read B-tree and name heap addresses if cached (otherwise found from root object header)
  if (cache_type == 1)
  {
    data_stream.read(reinterpret_cast<char *>(&root_btree_address), 8);
    data_stream.read(reinterpret_cast<char *>(&root_name_heap_address), 8);
    root_has_symbol_table = true;
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read HDF5 local heap
// Inputs:
//   heap_address: global address of start of heap
// Outputs:
//   returned value: global address of start of heap data segment
// Notes:
//   Changes stream pointer.
//   Must have size of offsets 8.
unsigned long int SimulationReader::ReadHDF5Heap(unsigned long int heap_address)
{
  // Check local heap signature and version
  std::vector<unsigned char> buffer;
  ReadHDF5Bytes(heap_address, 32, buffer);
  if (not SignatureMatches(buffer.data(), "HEAP"))
    throw BlacklightException("Unexpected HDF5 heap signature.");
  if (buffer[4] != 0)
    throw BlacklightException("Unexpected HDF5 heap version.");

  // Read address of data segment (after data segment size and offset to head of free list)
  return ReadLE(buffer.data() + 24, 8);
}

//--------------------------------------------------------------------------------------------------

// Function to collect all messages in an HDF5 object header
// Inputs:
//   address: global address of object header
// Outputs:
//   messages: all non-null, non-continuation messages, in file order
// Notes:
//   Handles object header versions 1 and 2.
//   Follows continuation messages only after the block containing them has been fully read, as
//       continuation messages may appear anywhere within a block.
//   Never reads past the end of a block, so header sizes are respected exactly.
//   Changes stream pointer.
//   Must have size of offsets 8.
//   Must have size of lengths 8.
void SimulationReader::ReadHDF5ObjectHeaderMessages(unsigned long int address,
    std::vector<HDF5Message> &messages)
{
  messages.clear();

  // Read header prefix
  std::vector<unsigned char> prefix;
  ReadHDF5Bytes(address, 4, prefix);
  bool version_2 = false;
  bool creation_order_tracked = false;
  std::vector<std::pair<unsigned long int, unsigned long int>> blocks;

  // Version 1: version, reserved, number of messages (2), reference count (4), header size (4),
  //     then padding to 8-byte alignment
  if (prefix[0] == 1)
  {
    ReadHDF5Bytes(address, 16, prefix);
    blocks.emplace_back(address + 16, ReadLE(prefix.data() + 8, 4));
  }

  // Version 2: "OHDR", version, flags, optional times and attribute limits, chunk #0 size
  else if (SignatureMatches(prefix.data(), "OHDR"))
  {
    version_2 = true;
    ReadHDF5Bytes(address, 6, prefix);
    if (prefix[4] != 2)
      throw BlacklightException("Unexpected HDF5 object header version.");
    unsigned char flags = prefix[5];
    std::size_t offset = 6;
    if (flags & 0b00100000)
      offset += 4 * 4;
    if (flags & 0b00010000)
      offset += 2 * 2;
    std::size_t chunk_size_bytes = static_cast<std::size_t>(1) << (flags & 0b00000011);
    creation_order_tracked = flags & 0b00000100;
    ReadHDF5Bytes(address + offset, chunk_size_bytes, prefix);
    unsigned long int chunk_size = ReadLE(prefix.data(), chunk_size_bytes);
    blocks.emplace_back(address + offset + chunk_size_bytes, chunk_size);
  }
  else
    throw BlacklightException("Unexpected HDF5 object header version.");

  // Go through blocks, appending continuation blocks to the queue as they are found
  std::size_t message_header_size = version_2 ? (creation_order_tracked ? 6 : 4) : 8;
  std::vector<unsigned char> block;
  for (std::size_t n_block = 0; n_block < blocks.size(); n_block++)
  {
    if (n_block > 100000)
      throw BlacklightException("Too many HDF5 object header continuation blocks.");
    unsigned long int block_address = blocks[n_block].first;
    std::size_t block_size = blocks[n_block].second;
    ReadHDF5Bytes(block_address, block_size, block);

    // Go through messages in block (any remainder too small for a message is a gap)
    std::size_t pos = 0;
    while (pos + message_header_size <= block_size)
    {
      // Read message header
      HDF5Message message;
      std::size_t message_size;
      if (version_2)
      {
        message.type = block[pos];
        message_size = ReadLE(block.data() + pos + 1, 2);
        message.flags = block[pos + 3];
      }
      else
      {
        message.type = static_cast<unsigned int>(ReadLE(block.data() + pos, 2));
        message_size = ReadLE(block.data() + pos + 2, 2);
        message.flags = block[pos + 4];
      }
      pos += message_header_size;
      if (pos + message_size > block_size)
        throw BlacklightException("HDF5 header message extends past end of its block.");
      message.data.assign(block.begin() + static_cast<std::ptrdiff_t>(pos),
          block.begin() + static_cast<std::ptrdiff_t>(pos + message_size));
      pos += message_size;

      // Queue continuation blocks
      if (message.type == 16)
      {
        if (message_size < 16)
          throw BlacklightException("Unexpected HDF5 continuation message size.");
        unsigned long int continuation_address = ReadLE(message.data.data(), 8);
        unsigned long int continuation_length = ReadLE(message.data.data() + 8, 8);
        if (version_2)
        {
          // Version 2 continuation blocks have "OCHK" signature and trailing checksum
          std::vector<unsigned char> signature;
          ReadHDF5Bytes(continuation_address, 4, signature);
          if (not SignatureMatches(signature.data(), "OCHK") or continuation_length < 8)
            throw BlacklightException("Unexpected HDF5 continuation block signature.");
          blocks.emplace_back(continuation_address + 4, continuation_length - 8);
        }
        else
          blocks.emplace_back(continuation_address, continuation_length);
      }

      // Record other non-null messages
      else if (message.type != 0)
        messages.push_back(std::move(message));
    }
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to split raw HDF5 attribute message into its parts
// Inputs:
//   message: raw attribute message
// Outputs:
//   name: attribute name
//   *p_datatype_raw: pointer into message at raw datatype description
//   *p_dataspace_raw: pointer into message at raw dataspace description
//   *p_data_raw: pointer into message at raw data
// Notes:
//   Handles attribute message versions 1, 2, and 3.
//   Must not have shared datatype or dataspace.
void SimulationReader::ParseHDF5AttributeMessage(const std::vector<unsigned char> &message,
    std::string &name, const unsigned char **p_datatype_raw, const unsigned char **p_dataspace_raw,
    const unsigned char **p_data_raw)
{
  // Check version and flags
  if (message.size() < 8)
    throw BlacklightException("Unexpected HDF5 attribute message size.");
  unsigned char version = message[0];
  if (version < 1 or version > 3)
    throw BlacklightException("Unexpected HDF5 attribute message version.");
  if (version >= 2 and message[1] & 0b00000011)
    throw BlacklightException("Shared HDF5 attribute datatypes and dataspaces not supported.");

  // Read sizes
  std::size_t name_size = ReadLE(message.data() + 2, 2);
  std::size_t datatype_size = ReadLE(message.data() + 4, 2);
  std::size_t dataspace_size = ReadLE(message.data() + 6, 2);
  std::size_t offset = version == 3 ? 9 : 8;

  // Version 1 pads each part to a multiple of 8 bytes
  std::size_t name_size_pad = 0, datatype_size_pad = 0, dataspace_size_pad = 0;
  if (version == 1)
  {
    name_size_pad = (8 - name_size % 8) % 8;
    datatype_size_pad = (8 - datatype_size % 8) % 8;
    dataspace_size_pad = (8 - dataspace_size % 8) % 8;
  }

  // Locate parts
  std::size_t name_offset = offset;
  std::size_t datatype_offset = name_offset + name_size + name_size_pad;
  std::size_t dataspace_offset = datatype_offset + datatype_size + datatype_size_pad;
  std::size_t data_offset = dataspace_offset + dataspace_size + dataspace_size_pad;
  if (dataspace_offset + dataspace_size > message.size() or data_offset > message.size())
    throw BlacklightException("Unexpected HDF5 attribute message size.");

  // Set outputs (name size includes null terminator)
  const char *name_raw = reinterpret_cast<const char *>(message.data() + name_offset);
  std::size_t name_length = 0;
  while (name_length < name_size and name_raw[name_length] != '\0')
    name_length++;
  name.assign(name_raw, name_length);
  *p_datatype_raw = message.data() + datatype_offset;
  *p_dataspace_raw = message.data() + dataspace_offset;
  *p_data_raw = message.data() + data_offset;
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to collect all attribute messages for an object
// Inputs:
//   header_messages: messages from object header
// Outputs:
//   attributes: raw attribute messages
// Notes:
//   Handles compact storage (attribute messages in header) and dense storage (attribute info
//       message pointing to fractal heap and v2 B-tree).
//   Changes stream pointer.
void SimulationReader::ReadHDF5AttributeMessages(const std::vector<HDF5Message> &header_messages,
    std::vector<std::vector<unsigned char>> &attributes)
{
  attributes.clear();
  for (const HDF5Message &message : header_messages)
  {
    // Compact storage
    if (message.type == 12)
    {
      if (message.flags & 0b00000010)
        throw BlacklightException("Shared HDF5 attribute messages not supported.");
      attributes.push_back(message.data);
    }

    // Dense storage
    else if (message.type == 21)
    {
      // Read attribute info message
      const std::vector<unsigned char> &data = message.data;
      if (data.size() < 2 or data[0] != 0)
        throw BlacklightException("Unexpected HDF5 attribute info message version.");
      std::size_t offset = 2;
      if (data[1] & 0b00000001)
        offset += 2;
      if (data.size() < offset + 16)
        throw BlacklightException("Unexpected HDF5 attribute info message size.");
      unsigned long int heap_address = ReadLE(data.data() + offset, 8);
      unsigned long int btree_address = ReadLE(data.data() + offset + 8, 8);
      if (heap_address == hdf5_undefined_address or btree_address == hdf5_undefined_address)
        continue;

      // Go through name index records: heap ID (8), message flags (1), creation order (4),
      //     hash (4)
      HDF5FractalHeap heap;
      ReadHDF5FractalHeapHeader(heap_address, heap);
      std::vector<std::vector<unsigned char>> records;
      ReadHDF5V2BTreeRecords(btree_address, 8, records);
      for (const std::vector<unsigned char> &record : records)
      {
        if (record.size() < 9 or heap.heap_id_length > 8)
          throw BlacklightException("Unexpected HDF5 attribute name index record.");
        if (record[8] & 0b00000010)
          throw BlacklightException("Shared HDF5 attribute messages not supported.");
        std::vector<unsigned char> object;
        ReadHDF5FractalHeapObject(heap, record.data(), object);
        attributes.push_back(std::move(object));
      }
    }
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to parse HDF5 link message
// Inputs:
//   data: raw link message
// Outputs:
//   name: link name
//   *p_address: object header address of target if hard link
//   returned value: flag indicating link is hard link
bool SimulationReader::ParseHDF5LinkMessage(const std::vector<unsigned char> &data, std::string &name,
    unsigned long int *p_address)
{
  if (data.size() < 2 or data[0] != 1)
    throw BlacklightException("Unexpected HDF5 link message version.");
  unsigned char flags = data[1];
  std::size_t offset = 2;
  unsigned char link_type = 0;
  if (flags & 0b00001000)
    link_type = data[offset++];
  if (flags & 0b00000100)
    offset += 8;
  if (flags & 0b00010000)
    offset += 1;
  std::size_t length_size = static_cast<std::size_t>(1) << (flags & 0b00000011);
  if (data.size() < offset + length_size)
    throw BlacklightException("Unexpected HDF5 link message size.");
  std::size_t name_length = ReadLE(data.data() + offset, length_size);
  offset += length_size;
  if (data.size() < offset + name_length)
    throw BlacklightException("Unexpected HDF5 link message size.");
  name.assign(reinterpret_cast<const char *>(data.data() + offset), name_length);
  offset += name_length;
  if (link_type != 0)
    return false;
  if (data.size() < offset + 8)
    throw BlacklightException("Unexpected HDF5 link message size.");
  *p_address = ReadLE(data.data() + offset, 8);
  return true;
}

//--------------------------------------------------------------------------------------------------

// Function to collect all hard links in a new-style (non-symbol-table) group
// Inputs:
//   header_messages: messages from group object header
// Outputs:
//   links: names and object header addresses of linked objects
// Notes:
//   Handles compact storage (link messages in header) and dense storage (link info message
//       pointing to fractal heap and v2 B-tree).
//   Changes stream pointer.
void SimulationReader::ReadHDF5Links(const std::vector<HDF5Message> &header_messages,
    std::vector<std::pair<std::string, unsigned long int>> &links)
{
  links.clear();
  std::string name;
  unsigned long int address = 0;
  for (const HDF5Message &message : header_messages)
  {
    // Compact storage
    if (message.type == 6)
    {
      if (ParseHDF5LinkMessage(message.data, name, &address))
        links.emplace_back(name, address);
    }

    // Dense storage
    else if (message.type == 2)
    {
      // Read link info message
      const std::vector<unsigned char> &data = message.data;
      if (data.size() < 2 or data[0] != 0)
        throw BlacklightException("Unexpected HDF5 link info message version.");
      std::size_t offset = 2;
      if (data[1] & 0b00000001)
        offset += 8;
      if (data.size() < offset + 16)
        throw BlacklightException("Unexpected HDF5 link info message size.");
      unsigned long int heap_address = ReadLE(data.data() + offset, 8);
      unsigned long int btree_address = ReadLE(data.data() + offset + 8, 8);
      if (heap_address == hdf5_undefined_address or btree_address == hdf5_undefined_address)
        continue;

      // Go through name index records: hash (4), heap ID (7)
      HDF5FractalHeap heap;
      ReadHDF5FractalHeapHeader(heap_address, heap);
      std::vector<std::vector<unsigned char>> records;
      ReadHDF5V2BTreeRecords(btree_address, 5, records);
      for (const std::vector<unsigned char> &record : records)
      {
        if (record.size() < 4 + heap.heap_id_length)
          throw BlacklightException("Unexpected HDF5 link name index record.");
        std::vector<unsigned char> object;
        ReadHDF5FractalHeapObject(heap, record.data() + 4, object);
        if (ParseHDF5LinkMessage(object, name, &address))
          links.emplace_back(name, address);
      }
    }
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read HDF5 fractal heap header
// Inputs:
//   address: global address of heap header
// Outputs:
//   heap: parameters needed for locating objects
// Notes:
//   Must have size of offsets 8.
//   Must have size of lengths 8.
//   Must not have I/O filters.
void SimulationReader::ReadHDF5FractalHeapHeader(unsigned long int address, HDF5FractalHeap &heap)
{
  // Check signature and version
  std::vector<unsigned char> buffer;
  ReadHDF5Bytes(address, 142, buffer);
  const unsigned char *p = buffer.data();
  if (not SignatureMatches(p, "FRHP"))
    throw BlacklightException("Unexpected HDF5 fractal heap signature.");
  if (p[4] != 0)
    throw BlacklightException("Unexpected HDF5 fractal heap version.");

  // Read parameters
  heap.heap_id_length = ReadLE(p + 5, 2);
  heap.io_filters_length = ReadLE(p + 7, 2);
  unsigned long int max_managed_size = ReadLE(p + 10, 4);
  heap.huge_btree_address = ReadLE(p + 22, 8);
  heap.table_width = ReadLE(p + 110, 2);
  heap.start_block_size = ReadLE(p + 112, 8);
  heap.max_direct_block_size = ReadLE(p + 120, 8);
  unsigned long int max_heap_size = ReadLE(p + 128, 2);
  heap.root_block_address = ReadLE(p + 132, 8);
  heap.current_num_rows = ReadLE(p + 140, 2);
  if (heap.io_filters_length != 0)
    throw BlacklightException("Filtered HDF5 fractal heaps not supported.");
  if (heap.table_width == 0 or heap.start_block_size == 0 or heap.max_direct_block_size == 0)
    throw BlacklightException("Unexpected HDF5 fractal heap parameters.");

  // Calculate sizes of fields in heap IDs
  heap.offset_size = (max_heap_size + 7) / 8;
  std::size_t max_direct_block_offset_size =
      (static_cast<std::size_t>(Log2Floor(heap.max_direct_block_size)) + 7) / 8;
  heap.length_size = LimitEncSize(max_managed_size);
  if (max_direct_block_offset_size < heap.length_size)
    heap.length_size = max_direct_block_offset_size;
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to convert offset within fractal heap address space to global file address
// Inputs:
//   heap: heap parameters
//   heap_offset: offset of object within heap
// Outputs:
//   returned value: global address of object
// Notes:
//   Follows doubling table of root indirect block and any child indirect blocks.
unsigned long int SimulationReader::LocateHDF5FractalHeapOffset(const HDF5FractalHeap &heap,
    unsigned long int heap_offset)
{
  // Handle root direct block (block offset 0, object offsets include block header)
  if (heap.root_block_address == hdf5_undefined_address)
    throw BlacklightException("Unexpected empty HDF5 fractal heap.");
  if (heap.current_num_rows == 0)
    return heap.root_block_address + heap_offset;

  // Prepare to walk doubling table
  int start_bits = Log2Floor(heap.start_block_size);
  unsigned long int first_row_bits =
      static_cast<unsigned long int>(start_bits + Log2Floor(heap.table_width));
  unsigned long int max_direct_rows =
      static_cast<unsigned long int>(Log2Floor(heap.max_direct_block_size) - start_bits + 2);
  unsigned long int indirect_address = heap.root_block_address;
  unsigned long int num_rows = heap.current_num_rows;
  unsigned long int block_offset = 0;
  std::vector<unsigned char> buffer;

  // Descend through indirect blocks
  for (int depth = 0; depth < 64; depth++)
  {
    // Check indirect block signature
    ReadHDF5Bytes(indirect_address, 4, buffer);
    if (not SignatureMatches(buffer.data(), "FHIB"))
      throw BlacklightException("Unexpected HDF5 fractal heap indirect block signature.");
    unsigned long int entries_address = indirect_address + 4 + 1 + 8 + heap.offset_size;

    // Find entry containing offset
    unsigned long int position = block_offset;
    unsigned long int entry_index = 0;
    bool descended = false;
    for (unsigned long int row = 0; row < num_rows and not descended; row++)
    {
      unsigned long int row_block_size =
          row == 0 ? heap.start_block_size : heap.start_block_size << (row - 1);
      for (unsigned long int col = 0; col < heap.table_width; col++, entry_index++)
      {
        if (heap_offset >= position + row_block_size)
        {
          position += row_block_size;
          continue;
        }
        ReadHDF5Bytes(entries_address + 8 * entry_index, 8, buffer);
        unsigned long int child_address = ReadLE(buffer.data(), 8);
        if (child_address == hdf5_undefined_address)
          throw BlacklightException("HDF5 fractal heap object in unallocated block.");
        if (row < max_direct_rows)
          return child_address + (heap_offset - position);
        indirect_address = child_address;
        num_rows = static_cast<unsigned long int>(Log2Floor(row_block_size)) - first_row_bits + 1;
        block_offset = position;
        descended = true;
        break;
      }
    }
    if (not descended)
      throw BlacklightException("HDF5 fractal heap offset out of range.");
  }
  throw BlacklightException("HDF5 fractal heap too deep.");
}

//--------------------------------------------------------------------------------------------------

// Function to read object from HDF5 fractal heap
// Inputs:
//   heap: heap parameters
//   heap_id: raw heap ID (heap.heap_id_length bytes)
// Outputs:
//   object: raw object contents
// Notes:
//   Handles managed, tiny, and unfiltered huge objects.
void SimulationReader::ReadHDF5FractalHeapObject(const HDF5FractalHeap &heap,
    const unsigned char *heap_id, std::vector<unsigned char> &object)
{
  if (heap_id[0] >> 6 != 0)
    throw BlacklightException("Unexpected HDF5 fractal heap ID version.");
  int id_type = (heap_id[0] >> 4) & 0b00000011;

  // Managed object: offset and length within heap address space
  if (id_type == 0)
  {
    unsigned long int heap_offset = ReadLE(heap_id + 1, heap.offset_size);
    std::size_t length = ReadLE(heap_id + 1 + heap.offset_size, heap.length_size);
    ReadHDF5Bytes(LocateHDF5FractalHeapOffset(heap, heap_offset), length, object);
  }

  // Huge object: stored separately, located directly from ID or through v2 B-tree
  else if (id_type == 1)
  {
    if (heap.heap_id_length >= 1 + 8 + 8)
    {
      unsigned long int address = ReadLE(heap_id + 1, 8);
      std::size_t length = ReadLE(heap_id + 9, 8);
      ReadHDF5Bytes(address, length, object);
      return;
    }
    std::size_t key_size = heap.heap_id_length - 1 < 8 ? heap.heap_id_length - 1 : 8;
    unsigned long int key = ReadLE(heap_id + 1, key_size);
    std::vector<std::vector<unsigned char>> records;
    ReadHDF5V2BTreeRecords(heap.huge_btree_address, 1, records);
    for (const std::vector<unsigned char> &record : records)
      if (record.size() >= 24 and ReadLE(record.data() + 16, 8) == key)
      {
        ReadHDF5Bytes(ReadLE(record.data(), 8), ReadLE(record.data() + 8, 8), object);
        return;
      }
    throw BlacklightException("Could not find huge HDF5 fractal heap object.");
  }

  // Tiny object: stored in ID itself
  else if (id_type == 2)
  {
    std::size_t length, offset;
    if (heap.heap_id_length <= 17)
    {
      length = (heap_id[0] & 0b00001111u) + 1;
      offset = 1;
    }
    else
    {
      length = ((static_cast<std::size_t>(heap_id[0] & 0b00001111u) << 8) | heap_id[1]) + 1;
      offset = 2;
    }
    if (offset + length > heap.heap_id_length)
      throw BlacklightException("Unexpected HDF5 tiny heap object length.");
    object.assign(heap_id + offset, heap_id + offset + length);
  }
  else
    throw BlacklightException("Unexpected HDF5 fractal heap ID type.");
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read all records from HDF5 version 2 B-tree
// Inputs:
//   address: global address of B-tree header
//   expected_type: B-tree type (1: huge objects, 5: link names, 8: attribute names)
// Outputs:
//   records: raw records, in no particular order
// Notes:
//   Must have size of offsets 8.
//   Must have size of lengths 8.
void SimulationReader::ReadHDF5V2BTreeRecords(unsigned long int address, int expected_type,
    std::vector<std::vector<unsigned char>> &records)
{
  records.clear();

  // Read header
  std::vector<unsigned char> buffer;
  ReadHDF5Bytes(address, 38, buffer);
  if (not SignatureMatches(buffer.data(), "BTHD"))
    throw BlacklightException("Unexpected HDF5 v2 B-tree signature.");
  if (buffer[4] != 0)
    throw BlacklightException("Unexpected HDF5 v2 B-tree version.");
  if (buffer[5] != expected_type)
    throw BlacklightException("Unexpected HDF5 v2 B-tree type.");
  unsigned long int node_size = ReadLE(buffer.data() + 6, 4);
  std::size_t record_size = ReadLE(buffer.data() + 10, 2);
  std::size_t tree_depth = ReadLE(buffer.data() + 12, 2);
  unsigned long int root_address = ReadLE(buffer.data() + 16, 8);
  unsigned long int root_num_records = ReadLE(buffer.data() + 24, 2);
  if (root_address == hdf5_undefined_address or root_num_records == 0)
    return;
  if (record_size == 0 or node_size < 10 + record_size)
    throw BlacklightException("Unexpected HDF5 v2 B-tree node size.");

  // Calculate sizes of child pointer fields at each depth (matches H5B2__hdr_init)
  const unsigned long int prefix_size = 10;
  std::vector<unsigned long int> max_num_records(tree_depth + 1);
  std::vector<unsigned long int> cum_max_num_records(tree_depth + 1);
  std::vector<std::size_t> cum_max_num_records_size(tree_depth + 1);
  max_num_records[0] = (node_size - prefix_size) / record_size;
  cum_max_num_records[0] = max_num_records[0];
  cum_max_num_records_size[0] = 0;
  std::size_t max_num_records_size = LimitEncSize(max_num_records[0]);
  for (std::size_t d = 1; d <= tree_depth; d++)
  {
    std::size_t pointer_size =
        8 + max_num_records_size + (d > 1 ? cum_max_num_records_size[d - 1] : 0);
    max_num_records[d] = (node_size - (prefix_size + pointer_size)) / (record_size + pointer_size);
    cum_max_num_records[d] =
        (max_num_records[d] + 1) * cum_max_num_records[d - 1] + max_num_records[d];
    cum_max_num_records_size[d] = LimitEncSize(cum_max_num_records[d]);
  }

  // Walk tree
  struct NodeReference
  {
    unsigned long int address;
    std::size_t num_records;
    std::size_t depth;
  };
  std::vector<NodeReference> stack;
  stack.push_back({root_address, root_num_records, tree_depth});
  while (not stack.empty())
  {
    // Read node
    NodeReference node = stack.back();
    stack.pop_back();
    std::size_t pointer_size = node.depth == 0 ? 0
        : 8 + max_num_records_size + (node.depth > 1 ? cum_max_num_records_size[node.depth - 1] : 0);
    std::size_t num_pointers = node.depth == 0 ? 0 : node.num_records + 1;
    ReadHDF5Bytes(node.address, 6 + node.num_records * record_size + num_pointers * pointer_size,
        buffer);
    if (not SignatureMatches(buffer.data(), node.depth == 0 ? "BTLF" : "BTIN"))
      throw BlacklightException("Unexpected HDF5 v2 B-tree node signature.");
    if (buffer[4] != 0 or buffer[5] != expected_type)
      throw BlacklightException("Unexpected HDF5 v2 B-tree node version or type.");

    // Collect records
    for (std::size_t n = 0; n < node.num_records; n++)
    {
      const unsigned char *record = buffer.data() + 6 + n * record_size;
      records.emplace_back(record, record + record_size);
    }

    // Queue children
    for (std::size_t n = 0; n < num_pointers; n++)
    {
      const unsigned char *pointer =
          buffer.data() + 6 + node.num_records * record_size + n * pointer_size;
      stack.push_back({ReadLE(pointer, 8), ReadLE(pointer + 8, max_num_records_size),
          node.depth - 1});
    }
  }
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read HDF5 root object header
// Inputs: (none)
// Outputs: (none)
// Notes:
//   For Athena++ data, allocates (first time only) and sets dataset_names, variable_names,
//       nums_variables.
//   Sets num_dataset_names and num_variable_names.
//   Sets root_btree_address, root_name_heap_address, root_data_segment_address, and
//       root_has_symbol_table if root group uses a symbol table.
//   Assumes root_object_header_address set.
//   Changes stream pointer.
//   Must have size of offsets 8.
//   Must be run on little-endian machine.
void SimulationReader::ReadHDF5RootObjectHeader()
{
  // Read all messages
  std::vector<HDF5Message> messages;
  ReadHDF5ObjectHeaderMessages(root_object_header_address, messages);

  // Check for old-style group symbol table
  for (const HDF5Message &message : messages)
    if (message.type == 17)
    {
      if (message.data.size() < 16)
        throw BlacklightException("Unexpected HDF5 symbol table message size.");
      root_btree_address = ReadLE(message.data.data(), 8);
      root_name_heap_address = ReadLE(message.data.data() + 8, 8);
      root_has_symbol_table = true;
    }
  if (root_has_symbol_table)
    root_data_segment_address = ReadHDF5Heap(root_name_heap_address);

  // Only inspect attributes for Athena++ data
  if (simulation_format != SimulationFormat::athena)
  {
    first_time_root_object_header = false;
    return;
  }

  // Go through attributes
  std::vector<std::vector<unsigned char>> attributes;
  ReadHDF5AttributeMessages(messages, attributes);
  bool root_grid_size_found = false;
  bool dataset_names_found = false;
  bool variable_names_found = false;
  bool num_variables_found = false;
  std::string name;
  const unsigned char *datatype_raw, *dataspace_raw, *data_raw;
  for (const std::vector<unsigned char> &attribute : attributes)
  {
    ParseHDF5AttributeMessage(attribute, name, &datatype_raw, &dataspace_raw, &data_raw);
    if (name == "RootGridSize")
    {
      root_grid_size_found = true;
      Array<int> root_grid_size;
      SetHDF5IntArray(datatype_raw, dataspace_raw, data_raw, root_grid_size);
      n_3_root = root_grid_size(2);
    }
    else if (name == "DatasetNames")
    {
      dataset_names_found = true;
      SetHDF5StringArray(datatype_raw, dataspace_raw, data_raw, first_time_root_object_header,
          &dataset_names, &num_dataset_names);
    }
    else if (name == "VariableNames")
    {
      variable_names_found = true;
      SetHDF5StringArray(datatype_raw, dataspace_raw, data_raw, first_time_root_object_header,
          &variable_names, &num_variable_names);
    }
    else if (name == "NumVariables")
    {
      num_variables_found = true;
      SetHDF5IntArray(datatype_raw, dataspace_raw, data_raw, num_variables);
    }
  }

  // Check that appropriate attributes were found
  if (not (root_grid_size_found and dataset_names_found and variable_names_found
      and num_variables_found))
    throw BlacklightException("Could not find needed file-level attributes.");
  if (num_variables.n1 != num_dataset_names)
    throw BlacklightException("DatasetNames and NumVariables file-level attribute mismatch.");

  // Update first time flag
  first_time_root_object_header = false;
  return;
}

//--------------------------------------------------------------------------------------------------

// Function to read a scalar, single-precision file attribute
// Inputs:
//   attribute_name: name of attribute
// Outputs:
//   *p_val: value set
// Notes:
//   Assumes root_object_header_address set.
//   Changes stream pointer.
//   Must have size of offsets 8.
//   Must be run on little-endian machine.
void SimulationReader::ReadHDF5FloatAttribute(const char *attribute_name, float *p_val)
{
  // Read all attributes
  std::vector<HDF5Message> messages;
  ReadHDF5ObjectHeaderMessages(root_object_header_address, messages);
  std::vector<std::vector<unsigned char>> attributes;
  ReadHDF5AttributeMessages(messages, attributes);

  // Find desired attribute
  std::string name;
  const unsigned char *datatype_raw, *dataspace_raw, *data_raw;
  for (const std::vector<unsigned char> &attribute : attributes)
  {
    ParseHDF5AttributeMessage(attribute, name, &datatype_raw, &dataspace_raw, &data_raw);
    if (name == attribute_name)
    {
      Array<float> attribute_array;
      SetHDF5FloatArray(datatype_raw, dataspace_raw, data_raw, attribute_array);
      *p_val = attribute_array(0);
      return;
    }
  }
  throw BlacklightException("Could not find needed file-level attributes.");
}
