enviGCMS: GC-MS Data Analysis for Environmental Science
================

[![CRAN status](http://www.r-pkg.org/badges/version/enviGCMS)](https://cran.r-project.org/package=enviGCMS) [![Download counter](http://cranlogs.r-pkg.org/badges/enviGCMS)](https://cran.r-project.org/package=enviGCMS) [![Total downloads](https://cranlogs.r-pkg.org/badges/grand-total/enviGCMS)](https://cran.r-project.org/package=enviGCMS) [![Project Status: Active - The project has reached a stable, usable state and is being actively developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)

`enviGCMS` provides functions for GC/LC-MS data analysis for environmental sciences. It features the native **HORIZON** (Heavy-first Ordered Recursive Inference with Zero-loop Optimal Navigation) engine for high-performance chemical formula decomposition, isotope pattern simulation, and Kind & Fiehn Seven Golden Rules validation with zero external dependencies.

Installation
------------

You can either use the stable version of `enviGCMS` from CRAN,

``` {r}
install.packages("enviGCMS")
```

or the current development snapshot from this GitHub repository:

``` {r}
remotes::install_github("yufree/enviGCMS")
```

This package has removed the depends/suggests on xcms package as it is a package with too many unstable depends. If you need to use the functions with xcms, please find the release version of enviGCMS 0.7.4 or install [rmwf](https://github.com/yufree/rmwf) package from github, which adopted most of those functions.

Usage
-----

Check this [vignette](http://yufree.github.io/enviGCMS/articles/GCMSDA.html) for Data analysis of GC-MS and LC-MS in Environmental Science.

Check this [vignette](http://yufree.github.io/enviGCMS/articles/PooledQC.html) for Pooled QC analysis in Environmental Science.

Detailed usage of functions in Environmental analysis could be found in this [paper](https://doi.org/10.1016/j.talanta.2016.11.046) and the vignettes in this package.

Related: the standalone multi-language HORIZON C++17 core, CLI, C ABI, Python SDK, browser sandbox ([https://yufree.github.io/horizon/](https://yufree.github.io/horizon/)), and manuscript reproducibility materials live in the dedicated [yufree/horizon](https://github.com/yufree/horizon) repository.

