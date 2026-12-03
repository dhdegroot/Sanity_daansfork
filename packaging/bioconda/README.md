# Bioconda recipe (draft)

`meta.yaml` and `build.sh` are the recipe for the `sanity` package on [Bioconda](https://bioconda.github.io).
The recipe that Bioconda builds is the copy in `recipes/sanity/` of
[bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes); this folder is where it is drafted and tested.
It needs a release of Sanity that has the Makefile of this branch (`CXX`, `CXXFLAGS`, `make install`) and the GPU fit.

## What the package is

* `Sanity`, `Sanity_distance` and `Sanity_gene_correlation` in the `bin` folder of the conda environment.
* linux-64, linux-aarch64, osx-64 and osx-arm64.
* x86-64 builds are compiled with `-march=x86-64-v3` and need a CPU with AVX2.
* The linux-64 build has the GPU fit, with the CUDA runtime linked statically (CUDA 12.9): the package depends on no
  CUDA package, needs only the NVIDIA driver to use a GPU, and fits on the CPU where there is none.
  The other platforms fit on the CPU.

## Before the pull request to Bioconda

1. Tag the release, then set `version` and the `sha256` of the release tarball in `meta.yaml`
   (`curl -L <url> | sha256sum`).
2. Confirm `license` (`GPL-3.0-only` or `GPL-3.0-or-later`) and `recipe-maintainers`.
3. Build and test on macOS (see below); so far only linux-64 has been built.

## Building it locally

In an environment with `bioconda-utils` (`mamba create -n bioconda -c conda-forge -c bioconda bioconda-utils`) and a
clone of bioconda-recipes:

```
cp -r packaging/bioconda path/to/bioconda-recipes/recipes/sanity
cd path/to/bioconda-recipes
bioconda-utils lint recipes config.yml --packages sanity
bioconda-utils build recipes config.yml --packages sanity
```

To build from a local checkout instead of a release, replace `url` and `sha256` under `source:` with
`path: /path/to/Sanity` (run `make clean` there first, so that no object files are copied), and set `version` to the
one in `src/Version.h`. With Docker, add `--docker --mulled-test` to build in Bioconda's own build image and test
the package in an otherwise empty container, as Bioconda's CI does.
