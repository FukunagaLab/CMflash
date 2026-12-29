# Third-party notices for CMflash

| Component | Source | License and attribution |
|---|---|---|
| Infernal | Official Infernal 1.1.5 source release | BSD-3-Clause. [License and copyright](upstream/infernal-1.1.5/LICENSE). The CM model-building adapter follows the BSD-licensed release's `src/cmbuild.c`. |
| HMMER | HMMER 3.4 bundled with Infernal 1.1.5 | BSD-3-Clause. [License and copyright](upstream/infernal-1.1.5/hmmer/LICENSE). |
| Easel | Easel 0.49 bundled with Infernal 1.1.5 | BSD-2-Clause. [License and copyright](upstream/infernal-1.1.5/easel/LICENSE). |
| ViennaRNA RNAlib | Subset of ViennaRNA Package 2.7.2, including Cephes files with their own source notices | [ViennaRNA license](upstream/viennarna-2.7.2/COPYING) and [authors](upstream/viennarna-2.7.2/AUTHORS). Credit goes to the ViennaRNA authors and the Institute for Theoretical Chemistry of the University of Vienna. |

The bundled sources are subsets of the
[Infernal 1.1.5 archive](https://eddylab.org/infernal/infernal-1.1.5.tar.gz)
and the [ViennaRNA 2.7.2 archive](https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_7_x/ViennaRNA-2.7.2.tar.gz).
Individual files, including the build scripts, retain their own notices.

## Changes made for CMflash

CMflash builds the libraries directly from the required source files.
The distribution omits standalone tools, test and benchmark drivers,
timing instrumentation, and unused modules. The Infernal configure script
and makefile generate a library-only build. The configuration uses the
`config.sub` shipped with HMMER and accepts the `arm64` alias for AArch64.

**Infernal 1.1.5**. The bundled
[`cm_pipeline.c`](upstream/infernal-1.1.5/src/cm_pipeline.c) allows HMM-banded
CYK hit alignment with posterior annotations disabled. Optimal-accuracy
alignment still requires posterior probabilities. The bundled
[`cm_parsetree.c`](upstream/infernal-1.1.5/src/cm_parsetree.c) omits the
per-node diagnostic print in `ParsetreeCount`.

**HMMER 3.4**. The bundled
[`p7_builder.c`](upstream/infernal-1.1.5/hmmer/src/p7_builder.c) and
[`hmmer.h`](upstream/infernal-1.1.5/hmmer/src/hmmer.h) add
`p7_BuilderUncalibrated`. CMflash uses it to construct a filter HMM, sets its
emission probabilities, and then uses Infernal calibration statistics.
The CMflash adapter reuses statistics across iterations of the same seed.

**Easel 0.49**. The bundled
[`esl_wuss.h`](upstream/infernal-1.1.5/easel/esl_wuss.h) renames a parameter
in the declaration of `esl_wuss_reverse` for C++ compatibility. The score
matrix constructor checks the alphabet
size before allocating storage.

**ViennaRNA RNAlib 2.7.2**. The bundled
[`params.c`](upstream/viennarna-2.7.2/src/ViennaRNA/params/params.c) uses
thread-local parameter cache entries and IDs so motif refinement can fold
different sequences concurrently. The bundled
[`partfunc.c`](upstream/viennarna-2.7.2/src/ViennaRNA/partfunc/partfunc.c) skips
the assignment to the legacy process-wide probability pointer `pr` in
`vrna_pf`. CMflash gets the base-pair probabilities from each fold compound.

CMflash adds
`cmflash_mfe_intervals` in [mfe.c](upstream/viennarna-2.7.2/src/ViennaRNA/mfe/mfe.c)
and [global.h](upstream/viennarna-2.7.2/src/ViennaRNA/mfe/global.h).
Candidate generation fills a band of the standard interval matrices and
skips the global exterior recursion. The global folding API retains the
full recurrence. The parameter loader and built-in parameter set
are limited to the Turner 1999 RNA parameters used by CMflash.

## Algorithm and score references

The tree-alignment substitution scores originate in Robert J. Klein and
Sean R. Eddy's RSEARCH RIBOSUM85–60 matrix. The RIBOSUM matrix is distributed
as `matrices/RIBOSUM85-60.mat` in the official Infernal source release.
CMflash uses the two-decimal values published in Figure 3 of the RSEARCH
paper for the single-nucleotide and base-pair blocks. It derives each gap
score by averaging the negative substitutions in that row and rounding to
two decimal places. [Klein and Eddy (2003), Figure 3](https://doi.org/10.1186/1471-2105-4-44)

CMflash's motif-discovery workflow follows the method of Zizhen Yao, Zasha
Weinberg and Walter L. Ruzzo. CMfinder 0.4.1.18's
`cmfinder04 --summarize` serves as the behavioral reference for the optional
Yao motif ranking. [CMfinder paper](https://doi.org/10.1093/bioinformatics/btk008) ·
[Weinberg CMfinder distribution](https://sourceforge.net/projects/weinberg-cmfinder/)

## Distribution of the combined build

The [CMflash license](LICENSE) applies to CMflash's own code. The Makefile
statically links the bundled libraries into one executable. Include the
applicable copyright and license notices when redistributing that executable.
The ViennaRNA license limits redistribution fees to media costs and requires
credit to the ViennaRNA authors and their institute.
[ViennaRNA redistribution terms](upstream/viennarna-2.7.2/COPYING)

## Additional notices for code incorporated in Easel

### MT19937-64 in `esl_rand64.c`

```text
Copyright (C) 2004, Makoto Matsumoto and Takuji Nishimura,
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. The names of its contributors may not be used to endorse or promote
   products derived from this software without specific prior written
   permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.
```

### ISC license for the sampling code in `esl_rand64_Deal`

```text
Copyright (2016) Kevin Lawler.

Permission to use, copy, modify, and/or distribute this software for any
purpose with or without fee is hereby granted, provided that the above
copyright notice and this permission notice appear in all copies.

THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF
OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.
```

### MIT license for the temporary-file code in `esl_tmpfile`

```text
Copyright (C) 1999-2001 David A. Wheeler.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
