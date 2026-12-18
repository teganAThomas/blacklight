#!/usr/bin/env python3
"""
Count the cells of an opacity table that have a negative Rosseland absorption opacity.

Reads the same text format as OpacityTableReader::Read() in
src/opacity_table_reader/opacity_table_reader.cpp (whitespace-separated values):
  num_freqs num_temps num_rho
  freq grid (keV)                 [num_freqs]
  temperature grid (keV)          [num_temps]
  density grid (g/cm^3)           [num_rho]
  frequency-integrated Rosseland  [num_temps, num_rho]
  frequency-integrated Planck     [num_temps, num_rho]
  Rosseland mean per group        [num_freqs, num_temps, num_rho]
  Planck mean per group           [num_freqs, num_temps, num_rho]
  Rosseland absorption per group  [num_freqs, num_temps, num_rho]   (optional)

Values are counted as stored in the file. Blacklight multiplies them by rho > 0, which does not
change their sign; the later free-free override and resampling to a uniform log T grid are not
applied here.

Usage:
  python count_negative_ross_absorption.py <opacity_file> [--list N]
"""

import argparse
import sys

import numpy as np

KEV_ERG = 1.602176634e-9
K_B = 1.380649e-16  # erg/K


def read_table(path):
  """Return a dict of the table's grids and blocks."""
  with open(path) as f:
    data = np.array(f.read().split(), dtype=float)

  num_freqs, num_temps, num_rho = (int(x) for x in data[:3])
  pos = 3

  def take(*shape):
    nonlocal pos
    n = int(np.prod(shape))
    if pos + n > data.size:
      raise ValueError(f'{path}: file ends at value {data.size}, needed {pos + n}')
    block = data[pos:pos + n].reshape(shape)
    pos += n
    return block

  table = {
      'freq_kev': take(num_freqs),
      'temp_kev': take(num_temps),
      'rho': take(num_rho),
      'ross_int': take(num_temps, num_rho),
      'plan_int': take(num_temps, num_rho),
      'ross': take(num_freqs, num_temps, num_rho),
      'plan': take(num_freqs, num_temps, num_rho),
      'ross_abs': None,
  }

  remaining = data.size - pos
  n_cube = num_freqs * num_temps * num_rho
  if remaining >= n_cube:
    table['ross_abs'] = take(num_freqs, num_temps, num_rho)
  if data.size - pos > 0:
    print(f'Warning: {data.size - pos} unread values at the end of the file.', file=sys.stderr)
  return table


def main():
  parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
  parser.add_argument('opacity_file', help='opacity table text file')
  parser.add_argument('--list', type=int, default=0, metavar='N',
                      help='also print the first N negative cells with their (nu, T, rho)')
  args = parser.parse_args()

  table = read_table(args.opacity_file)
  ross_abs = table['ross_abs']
  if ross_abs is None:
    print('No Rosseland absorption-only table in this file (Blacklight would use the Rosseland '
          'mean table instead).')
    ross_mean_neg = np.count_nonzero(table['ross'] < 0)
    print(f'Negative cells in the Rosseland mean table: {ross_mean_neg} of {table["ross"].size}')
    return

  neg = ross_abs < 0
  num_neg = np.count_nonzero(neg)
  print(f'Table shape (freqs, temps, rhos): {ross_abs.shape}')
  print(f'Negative Rosseland absorption cells: {num_neg} of {ross_abs.size} '
        f'({100.0 * num_neg / ross_abs.size:.4g}%)')

  if num_neg and args.list > 0:
    nu_hz = table['freq_kev'] * KEV_ERG / 6.62607015e-27
    temp_k = table['temp_kev'] * KEV_ERG / K_B
    print(f'\n{"k":>5} {"j":>5} {"i":>5} {"nu (Hz)":>12} {"T (K)":>12} {"rho (g/cc)":>12} '
          f'{"kappa":>12}')
    for k, j, i in np.argwhere(neg)[:args.list]:
      print(f'{k:5d} {j:5d} {i:5d} {nu_hz[k]:12.4e} {temp_k[j]:12.4e} {table["rho"][i]:12.4e} '
            f'{ross_abs[k, j, i]:12.4e}')


if __name__ == '__main__':
  main()
