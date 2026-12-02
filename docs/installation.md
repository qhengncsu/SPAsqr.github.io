---
layout: default
title: Installation
nav_order: 2
description: "Installing the GRAB binary (SPAsqr) and the external tools used by the workflows."
has_children: false
---

# **Installation**

Install [GRAB](https://github.com/GeneticAnalysisinBiobanks/GRAB) to run SPA<sub>SQR</sub>. You can build it locally or download a binary.

## Option 1 — Build from source (recommended)

We recommend building locally so GRAB can use your CPU’s SIMD instructions (AVX2 or AVX-512 on x86, NEON on ARM). You need a C++17 compiler and GNU `make`. All third-party libraries are included.

```bash
git clone --depth=1 https://github.com/GeneticAnalysisinBiobanks/GRAB.git
cd GRAB
make -j
build/grab2 --version
```

## Option 2 — Prebuilt binary

Download the archive for your platform from the [GRAB releases page](https://github.com/GeneticAnalysisinBiobanks/GRAB/releases/latest). Prebuilt binaries are available for `linux-x86_64`, `linux-aarch64`, `macos-arm64`, and `windows-x86_64`.

## External tools

Choose one tool to train the LOCO scores. For Workflow 2, you also need a tool to build the sparse GRM.

- [**LDAK-KVIK**](https://dougspeed.com/ldak-kvik/) — LOCO scores. Download the prebuilt binary.
- [**REGENIE**](https://rgcgithub.github.io/regenie/) — `conda install -c conda-forge -c bioconda regenie`.
- [**PLINK 2**](https://www.cog-genomics.org/plink/2.0/) — sparse GRM. Download the prebuilt binary.
