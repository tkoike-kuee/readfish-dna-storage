# Data

This directory contains data for addresses, payloads, and synthesized sequences.

## Directory Structure

- `original/`: `address*_payload.bin` files grouped by `1000bp`, `1500bp`, and `3000bp`.
- `sequences/address/`: FASTA files containing address sequences.
- `sequences/payload/`: FASTA files containing payload sequences, grouped by length and address.
- `sequences/synthesis/`: FASTA files containing synthesized sequences, grouped by length and address.

FASTA files use the `*.fasta` extension, and binary data files use `*.bin`. Where present, length-specific subdirectory names indicate the payload length.
