<img src="./docs/logos/logo-small.svg" href="" alt="" width="100%">   


**License:** [![License](https://img.shields.io/badge/License-GNU_AGPLv3-orange.svg)](https://github.com/SolavLab/indentify/blob/main/LICENSE)


# Table of contents
- [Project Summary](#Summary)
- [How to cite](#Citation)
- [Installation](#Installation)
- module I: [ *Axisymmetric Indentation*](#Axisymmetric)
- module II: [*Objective Function Analysis*](#ObjectiveFunction)
<!-- - module III: [*Parameter Identification*](#Identification) -->

# Project Summary <a name="Summary"></a>
*indentify* is an open-source MATLAB project designed for exploring the identifiability of soft-tissue material parameters (hyperelastic laws) from noninvasive indentation test and inverse finite-element analysis. *indentify* utilizes the open-sourced software [GIBBON MATLAB toolbox](https://gibboncode.org) and [FEBio](https://febio.org/) nonlinear FE solver to create an automated and customizable environment for characterizing and solving the inverse problem with synthetic test data.

Current modules capabilities:
1. [*Axisymmetric Indentation*](#Axisymmetric): Carry out preliminary, bulk calculations, on a customizable FE model.
2. [*Objective Function Analysis*](#ObjectiveFunction): Define, evaluate and visualize the objective function.
3. [*Parameter Identification*](#Identification): Implement and compare nonlinear optimization schemes for minimizing the objective function.

# How to cite <a name="Citation"></a>
If you use *indentify* in your work, please cite both the paper and this repository:

1. **Paper:** Oddes, Z., & Solav, D. (2023). Identifiability of soft tissue constitutive parameters from in-vivo macro-indentation. *Journal of the Mechanical Behavior of Biomedical Materials*, 140, 105708. https://doi.org/10.1016/j.jmbbm.2023.105708 (open-access preprint available on [engrXiv](https://engrxiv.org/preprint/view/2697))

2. **Software:** Oddes, Z., & Solav, D. *indentify* [Computer software]. GitHub. https://github.com/SolavLab/indentify

BibTeX:
```bibtex
@article{Oddes2023,
  author  = {Oddes, Zohar and Solav, Dana},
  title   = {Identifiability of soft tissue constitutive parameters from in-vivo macro-indentation},
  journal = {Journal of the Mechanical Behavior of Biomedical Materials},
  volume  = {140},
  pages   = {105708},
  year    = {2023},
  doi     = {10.1016/j.jmbbm.2023.105708}
}

@misc{indentify,
  author       = {Oddes, Zohar and Solav, Dana},
  title        = {indentify},
  howpublished = {\url{https://github.com/SolavLab/indentify}},
  note         = {GitHub repository}
}
```

# Installation <a name="Installation"></a>
##### *indentify*
Create a local copy of *indentify* by simply cloning the latest repository to your preferred `<local directory>`:
1. `cd <local directory>`   
2. `git init`  
3. `git clone https://github.com/SolavLab/indentify`

Alternatively, download and unzip the [files](https://github.com/SolavLab/indentify/archive/main.zip) manually.

##### Third-party apps
Before *indentify* can be used, the following software packages must be installed (follow instructions in links):
* [FEBio](https://febio.org/downloads/)
* [gibbonCode/GIBBON](https://github.com/gibbonCode/GIBBON)
* *MATLAB - Optimization Toolbox™* (`HOME tab` &rightarrow; `environment` &rightarrow; `Add-Ons Explorer`)
* [yamlmatlab](https://github.com/jerelbn/yamlmatlab) (**already included with *indentify*)**

# Getting Started
***important:*** make sure to add the *indentify* folder (`<indentify directory>`) <u>and</u> subfolders to MATLAB's search path:
>  `HOME tab` &rightarrow; `environment` &rightarrow; `Set path` &rightarrow; `add with subfolders` &rightarrow; `<indentify directory>`  
> **or**  
> `command line` &rightarrow; `addpath(genpath('<indentify directory>'))`

## Axisymmetric Indentation <a name="Axisymmetric"></a>
Exploring material parameters identifiability and sensitivity, often requires preliminary numerical data obtained by numerous FE simulations, which is later used to evaluate the objective function. As such, *indentify* utilizes GIBBON to implement an automation script for writing and executing FE models in batch: [`AxisymIndent_main.m`][AxisymIndent_main.m].

The first section of [`AxisymIndent_main.m`][AxisymIndent_main.m] contains user-specified parameters which define the jobs that are to be carried in that analysis. After the user specifies the  master directory for the analysis (`runPath`), a separate subdirectory (`savePath`) is created automatically for each job in the batch, wherein an appropriate FEBio input file (.feb) is written and solved with FEBio's solver.

An analysis may contain one or more jobs varying by mesh size and/or material parameters according to the following user-specified parameters, which are treated as vectors: `mesh_density_facotr`,`P1`,`P2` and `k_factor`. Therefore, the total amount of jobs in an analysis is given by the product of their lengths (see example 1).

>**Example 1**: setting `mesh_density_facotr=1:10` and the rest as scalars will yield 10 jobs in total with increasingly finer meshes (useful for mesh convergence studies).

For parameter identifiability analysis, set the values of `P1` and `P2` to cover the parameter space with the desired ranges and resolutions (see example 2).

>**Example 2**: setting `mat_type='OG'`, `P1=[1:1:51]*1e-3`, `P2=[1:1:37]` and the rest as scalars, will repeat the indentation test over a grid of 51x37 parameter sets with the first-order Ogden material model (1887 jobs in total). See Table 2 in paper.

## Objective Function Analysis <a name="ObjectiveFunction"></a>
The purpose of this module is to investigate the contribution of different measurement modalities, namely indentation forces-depth and full-field surface displacement measurement, to the identifiability of several hyperselastic constitutive parameters.

The main script of this module, [`SensitivityAnalysis_main.m`][SensitivityAnalysis_main.m], performs post-processing on the data generated by the [*Axisymmetric Indentation*](#Axisymmetric) module. This includes the objective function definition ([`objFun.m`][objFun.m]), evaluation, visualization over a 2D parameter space, and exportation ([`MakePlots.m`][MakePlots.m]). *indentify* currently supports 2D and 3D contour, surface, and scatter plots of the objective function and its gradient magnitude at various indentation depths (visualization type controlled by value of `colormap_data_field` in [`SensitivityAnalysis_main.m`][SensitivityAnalysis_main.m]).

Additionally, [`MakePlots.m`][MakePlots.m] uses finite-differences to derive a second order approximation to the objective function at the global minimum, and displays heatmaps of certain of its properties which are helpful for evaluating the sensitivity. For a detailed explanation on the outputted visuals and practical examples, see [Oddes & Solav (2023)](https://doi.org/10.1016/j.jmbbm.2023.105708) ([open-access preprint](https://engrxiv.org/preprint/view/2697)).


<!-- ## Parameter Identification <a name="Identification"></a> -->


<!-- Links to m-files  -->
[AxisymIndent_main.m]: <./lib/Axisymmetric%20Indentation/AxisymIndent_main.m>
[SensitivityAnalysis_main.m]: <./lib/Objective%20Function%20Analysis/Sensitivity%20Analysis/SensitivityAnalysis_main.m>
[MakePlots.m]: <./lib/Objective%20Function%20Analysis/Sensitivity%20Analysis/MakePlots.m>
[objFun.m]: <./lib/Objective%20Function%20Analysis/objFun.m>


