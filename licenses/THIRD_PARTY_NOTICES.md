# Third-party notices and license scope

This distribution adds the MIT license **after** commit
`ab34ac32a40e5a4261c20794e6a7876408299720`. The annotated
`research-software-v1.0.1` tag and all frozen scientific refs retain their
original objects. The tagged tree has no first-party license file.

MIT applies to the first-party contributions the project rightsholder has
authorized in the files listed in [MIT-CODE-FILES.txt](../provenance/MIT-CODE-FILES.txt).
The project’s initial scaffold is attributed in Git to Mehdi Chahed.
Git author metadata alone establishes no chain of title.
The same 65 files retain the existing MIT scope. The additional first-party
experimental code and its historical versions are furnished for the
requested academic review under their recorded licensing status, with no
new license grant. The Git history preserves the original author attribution,
commit IDs and tag objects.

| Component                         | Terms and treatment                                                                                                                                                                                                                                                                                                                                                                                                                                       |
| --------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| seismicGWAS 1.0.0                 | BSD-3-Clause, Copyright (c) 2024, ylaboratory. The Python specificity implementation follows the published method and package behavior. The R wrappers call separately installed seismicGWAS, including its documented example. Any upstream material retains BSD-3-Clause. The notice supplied in the installed package is preserved verbatim. [Upstream notice](seismicGWAS-BSD-3-Clause.txt) · [Package source](https://github.com/ylaboratory/seismic) |
| MAGMA 1.10                        | Distributed separately by its publisher under standard copyright. The author specifies GPLv3 for MAGMA 1.0 only. This archive contains project wrappers and installation instructions. [MAGMA distribution and version terms](https://github.com/cadeleeuw/MAGMA#original-version-v10)                                                                                                                                                                     |
| R and Bioconductor                | Installed separately. The pinned SingleCellExperiment, scran and scuttle distributions declare GPL-3. The pinned clusterProfiler declares Artistic-2.0. Their code and data stay with their respective distributions. [Bioconductor package directory](https://bioconductor.org/packages/release/BiocViews.html)                                                                                                                                           |
| Python, Conda and reporting tools | The environment files list versions for separate installation, including Snakemake, AnnData, NumPy, SciPy, pandas, Zarr, h5py, PyArrow and Matplotlib. Each dependency retains its own license. Quarto, Graphviz, compilers, fonts and other runtime files are acquired separately. [Environment pins](../envs/) · [Installation](../README.md#run-the-original-analysis-from-raw-inputs)                                                                  |

The audit covered the archived source selections, the repository's
attribution history, the pinned seismicGWAS notice, the installed R
package metadata and the publishers' distribution terms. This archive
ships project source, recipes and the saved project evidence listed in
[RESTORED-EVIDENCE.tsv](../provenance/RESTORED-EVIDENCE.tsv). It carries no third-party software
distributions, binaries or installed environments. The MIT grant does
not change any dependency's license.

Data terms and excluded materials are documented in
[DATA_LICENSING.md](DATA_LICENSING.md).
