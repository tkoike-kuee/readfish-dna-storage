# Adaptive Sampling Plugin for DNA Data Storage

A ReadFish plugin for adaptive sampling workflows in DNA data storage applications.

This repository provides a custom aligner backend that runs mapping logic with `parasail` and is intended to be used as a ReadFish plugin. The goal is to enable read selection and region-based adaptive sampling in a lightweight, plugin-friendly way.

## Overview

ReadFish is a Python package that integrates with the Read Until API. This repository adds a plugin module that exposes a `parasail` backend for random access in DNA data storage.

The implementation is designed to be parasail-centric: real mapping is performed by `parasail`, while the `mappy.Alignment`-style object is retained only for logging compatibility where needed.

## Requirements

Before using this plugin, install the following:

- [ReadFish](https://github.com/LooseLab/readfish)
- `parasail`

Install `parasail` with:

```bash
pip install parasail
```

## Installation

1. Install ReadFish.
2. Install `parasail`.
3. Copy the files in this repository into the ReadFish plugin directory.
4. Register the plugin name in ReadFish's configuration.

## Configuration

Add the following entry to the `builtins` mapping in ReadFish's `_config.py`:

```python
builtins = {
    "dorado": "dorado",
    "mappy": "mappy",
    "mappy_rs": "mappy_rs",
    "mappy-rs": "mappy_rs",
    "no_op": "_no_op",
    "parasail": "parasail_aligner",
}
```

This enables `parasail` to be resolved as the aligner plugin for this repository.

## Notes

This plugin is a minimal wrapper for ReadFish integration. It keeps the external plugin interface familiar while using `parasail` as the alignment engine for the actual mapping step.
