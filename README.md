# Indentify: anisotropic material parameter identification by indentation

MATLAB/FEBio research code for investigating the identifiability of anisotropic hyperelastic constitutive parameters from indentation measurements using inverse finite-element analysis (iFEA). The framework combines indentation force–depth measurements and full-field, three-dimensional surface displacements obtained by digital image correlation (DIC).

The code extends the [indentify](https://github.com/SolavLab/indentify) framework to support anisotropic indentation simulations, parameter-space exploration, objective-function analysis, local uncertainty quantification, and inverse material parameter identification using synthetic and experimental measurements.

> **Release status:** Research-code recovery in progress. This documentation describes the recovered implementation; the exact paper configurations, datasets, final plotting scripts, and tested software versions must be confirmed before the public release. The commands below are a setup and execution guide, not a claim of end-to-end validation.

<!-- Before publication: insert a representative, permission-cleared figure here, e.g.
![Indentation experiment, finite-element model and identified material response](docs/figures/workflow.png)
-->

## Contents

- [Overview](#overview)
- [Software requirements](#software-requirements)
- [Installation](#installation)
- [Repository structure](#repository-structure)
- [Running the analyses](#running-the-analyses)
- [Data and reproducibility](#data-and-reproducibility)
- [Known limitations](#known-limitations)
- [Citation and acknowledgements](#citation-and-acknowledgements)
- [License](#license)

## Overview

The workflow is designed to investigate how the choice of measurements, material model, and indentation conditions affects material parameter identification.

1. Define a specimen mesh, a spherical indenter, a hyperelastic constitutive law, and loading and contact conditions.
2. Generate and run FEBio simulations for individual parameter sets or a parameter grid.
3. Evaluate force and displacement objective-function components relative to a reference test.
4. Analyze objective-function shape and use its local Hessian to investigate parameter sensitivity and uncertainty under specified measurement-error assumptions.
5. For experimental inverse analysis, import MatchID DIC data, map surface measurements to the FE mesh, and synchronize them with force–depth measurements.
6. Minimize a weighted objective function to estimate material parameters.

```mermaid
flowchart TD
    A[Geometry, mesh and material parameters] --> B[MATLAB / GIBBON model generation]
    B --> C[FEBio simulations]
    C --> D[Force, nodal positions and displacements]
    D --> E[Objective-function components]
    S[Synthetic reference simulation] --> E
    D --> I[Iterative inverse FE analysis]
    F[Experimental MatchID DIC CSV] --> G[DIC-to-FE mesh mapping]
    G --> I
    H[Experimental force-depth measurements] --> I
    E --> J[Sensitivity and Hessian-based uncertainty analysis]
    I --> K[Identified material parameters]
```

The recovered anisotropic indentation solver has implemented FEBio material definitions for transversely isotropic Mooney–Rivlin, transversely isotropic Veronda–Westmann, fiber-reinforced Ogden, and fiber-reinforced neo-Hookean models. Other material names appear in the settings and parameter-parsing code, but should not be treated as validated or fully implemented without checking the corresponding FEBio material definition.

## Software requirements

| Dependency | Purpose | Version |
| --- | --- | --- |
| [MATLAB](https://www.mathworks.com/products/matlab.html) | Main analysis environment | To be confirmed from the original runs |
| MATLAB Optimization Toolbox | `fmincon`, `lsqnonlin` and optimization options | Match MATLAB release |
| MATLAB Statistics and Machine Learning Toolbox | `pdist2` in the DIC mapping workflow | Match MATLAB release |
| [FEBio](https://febio.org/) | Nonlinear finite-element solver | Input specification 4.0 in the recovered anisotropic solver; exact solver version to be confirmed |
| [GIBBON](https://github.com/gibbonCode/GIBBON) | FE mesh processing, FEBio interface, visualization | Original compatible release or commit to be recorded |
| `DIC_matlab_tools` | MatchID CSV import and restructuring | Original repository URL and compatible commit to be recorded; required for experimental DIC workflows |
| [yamlmatlab](https://github.com/jerelbn/yamlmatlab) | Writing YAML run metadata | Bundled in `lib/Utilities/yamlmatlab-master/` in the recovered snapshot |

The recovered main scripts use MATLAB desktop dialogs and interactive plots, and were configured for Windows. Linux/macOS or unattended execution has not been verified. MatchID is needed to generate the original DIC exports, but is not necessarily needed to process already-exported CSV files.

## Installation

1. Clone this repository using the GitHub **Code** button (or download a release archive). Keep the repository and third-party dependencies in separate directories.
2. Install FEBio and GIBBON using their respective documentation; configure GIBBON so that it can locate and launch FEBio. Run one of GIBBON's FEBio examples to check the installation before using the research scripts.
3. Obtain the approved version of `DIC_matlab_tools` if using experimental data. Keep its upstream source, version and licensing information with the project documentation.
4. Start MATLAB in the repository root. For the recovered directory structure, use:

   ```matlab
   repoRoot = pwd; % MATLAB current folder must be the repository root
   addpath(genpath(fullfile(repoRoot, 'lib')));

   % Set these to your actual installations (GIBBON and optional DIC tools).
   % If GIBBON was already configured, do not add a second copy.
   % addpath(genpath('PATH_TO_GIBBON'));
   % addpath('PATH_TO_DIC_matlab_tools');

   outputRoot = fullfile(repoRoot, 'results');
   if ~isfolder(outputRoot)
       mkdir(outputRoot);
   end
   setenv('DEFAULT_RUNNING_FOLDER', outputRoot);
   ```

   This uses the recovered `lib/Utilities/` copy of the utilities rather than adding the duplicate top-level `Utilities/` directory. Some duplicate files differ; the correct versions must be verified for the paper release. Do not indiscriminately add every recovered folder to the MATLAB path.

5. Check that MATLAB resolves the expected functions:

   ```matlab
   which runAnisotropicIndentation -all
   which calcObjFun_anisotropic_indent -all
   which runMonitorFEBio -all
   which yaml.WriteYaml -all
   which getHessian -all
   which loadDataFiles -all

   % Experimental DIC workflow only:
   which loadTable -all
   which getSnapshot -all
   which getDataPoints -all
   ```

   If a function is not found or multiple incompatible copies appear, resolve the path or dependency before proceeding.

6. Update the script-specific input and output paths. Several recovered scripts still contain absolute paths to the original research computer. Replace them with paths to the provided data and meshes before running. The final release should use portable repository-relative paths or a documented configuration file.

## Repository structure

The following source directories and entry points are present in the recovered code. Links refer to their existing locations; keep these links updated if the layout changes.

| Location | Purpose |
| --- | --- |
| [`lib/Simulation codes/`](lib/Simulation%20codes/) | Forward FE simulation, model geometry and batch execution |
| [`lib/Objective Function Analysis/`](lib/Objective%20Function%20Analysis/) | Force and displacement objective functions and sensitivity analyses |
| [`lib/Parameter Identification/`](lib/Parameter%20Identification/) | DIC-to-mesh mapping and inverse parameter identification |
| [`lib/Utilities/`](lib/Utilities/) | FEBio log import, numerical differentiation, nodal weights, YAML support and other helpers |
| `Utilities/` | Legacy duplicate utilities; retain in the private recovery archive until reconciled |
| `docs/` | Project documentation and figures |

Recommended additional directories for the curated public release (not all exist in the recovered snapshot):

```text
configs/               # Parameter sets, mesh and contact settings per study
meshes/                # Required FE meshes and reference contact-surface meshes
data/                 # Small example inputs, dataset manifest and download instructions
    experimental/     # Approved experimental data or links to archived datasets
    synthetic/        # Reference outputs for a small reproducibility case
examples/              # A minimal verified end-to-end example
paper/                 # Final figure-generation scripts and figure-to-case mapping
results/               # Locally generated outputs (normally excluded from Git)
```

The directory names above are a proposed release layout. Until inputs have been recovered and paths updated, use the existing source locations and select inputs explicitly as described below.

## Running the analyses

### 1. Generate forward FE simulations

The main anisotropic batch driver is [`bulk_simulation_main.m`](lib/Simulation%20codes/bulk_simulation_main.m). An alternate recovered driver is [`anisotropicIndent_main.m`](lib/Simulation%20codes/anisotropicIndent_main.m). For axisymmetric indentation, see [`AxisymIndent_main.m`](lib/Simulation%20codes/AxisymIndent_main.m).

In the batch driver's user-defined settings:

- Specify the material type and parameter values/ranges (`mat_type`, `matParameters`). Confirm that the parameter ordering matches the selected solver material model.
- Set the specimen mesh (`mesh_path`, with `V` and `E` in the MAT file for the indentation branch), element type, indenter radius and prescribed indentation displacement.
- Set contact parameters, friction coefficient, loading conditions and requested output points (`timeMust`).
- Select the indentation analysis type and an output directory when prompted.
- For a first smoke test, use one known convergent material parameter set. Do not start a large grid until FEBio has been verified to run successfully.
- For a sensitivity analysis, use a grid with a known reference parameter set, and sufficient neighboring samples for the selected finite-difference stencil. The driver also allows skipping some simulations; use a complete grid if full objective-space plots are required.

Run from the MATLAB command window after setup:

```matlab
bulk_simulation_main
```

The driver calls [`runAnisotropicIndentation.m`](lib/Simulation%20codes/runAnisotropicIndentation.m) for indentation. It constructs the FEBio input, runs the solver and writes nodal displacement/position and rigid-body force outputs at specified time points. The batch driver also provides tension and compression branches using `runUniaxial.m`.

Typical generated structure for executed indentation cases:

```text
<run_directory>/
    run_log.mat
    run_log.txt
    test_1/
        test.txt
        febio_spec.mat
        tempModel.feb
        tempModel_disp_out.txt
        tempModel_pos_out.txt
        tempModel_indenter_RB_out.txt
        ...
    test_2/
        ...
    analysis/
        test_data.mat  # created by post-processing
```

Check the FEBio termination status and run metadata before accepting the results. The saved metadata may contain original absolute `savePath` values; rebase them if moving existing runs to another computer.

### 2. Evaluate objective functions, sensitivity and uncertainty

Use [`SensitivityAnalysis_anisotropic_main.m`](lib/Objective%20Function%20Analysis/Sensitivity%20Analysis/SensitivityAnalysis_anisotropic_main.m) after completing an anisotropic indentation parameter sweep.

```matlab
SensitivityAnalysis_anisotropic_main
```

Select the run directory containing `run_log.mat` and its simulation subfolders. Select a reference simulation by matching the known parameter vector or selecting the corresponding `test_N` directory. The script reads the simulation logs, evaluates the objective components and creates or loads `analysis/test_data.mat`. Enable recomputation and saving if required.

[`calcObjFun_anisotropic_indent.m`](lib/Objective%20Function%20Analysis/calcObjFun_anisotropic_indent.m) evaluates normalized squared force residuals (`Ff`) and nodally weighted normalized squared surface-displacement residuals (`Fu_x`, `Fu_y`, `Fu_z`). A weighted objective can be assembled from these components and summed across load steps as appropriate for the analysis.

The sensitivity script calculates finite-difference Hessians of the component objectives in normalized parameter coordinates. It also uses constrained optimization (`fmincon`) to explore measurement-component weights and local parameter uncertainty under specified normalized measurement errors. The recovered settings use 0.05 for force and displacement errors; these are editable assumptions, not universal measurement uncertainties or a confirmed paper configuration.

Record the reference parameter vector, parameter grid, finite-difference order, ROI, objective weights, noise assumptions and loading steps for each reported analysis. The experimental-reference branch in this recovered sensitivity script is unfinished; the synthetic-reference workflow is the implemented route to verify first.

For earlier axisymmetric analyses, see [`SensitivityAnalysis_main.m`](lib/Objective%20Function%20Analysis/Sensitivity%20Analysis/SensitivityAnalysis_main.m), [`MakePlots.m`](lib/Objective%20Function%20Analysis/Sensitivity%20Analysis/MakePlots.m) and [`objFun.m`](lib/Objective%20Function%20Analysis/objFun.m).

### 3. Prepare experimental DIC results

Run [`iFEA_barycentric_coordinates.m`](lib/Parameter%20Identification/iFEA_barycentric_coordinates.m) to map measured surface positions and displacements to the FE surface nodes.

Required inputs:

- A reference mesh MAT file with `ref_mesh.nodes` and `ref_mesh.faces` (the actual variable and field names used in the recovered code).
- A MatchID CSV export with transformed coordinates and displacement fields (`transX`, `transY`, `transZ`, `transU`, `transV`, `transW` after import).
- An optional origin-translation MAT file containing `origin`.
- The matching FE mesh, coordinate convention and a documented region of interest (ROI).

Set `saveOn = 1` in the script before running to enable output saving; the recovered default is `0`.

```matlab
iFEA_barycentric_coordinates
```

Select the reference mesh, CSV and optional origin file. Confirm the interactively selected surface nodes and save the selection. The script uses normalized inverse-distance weights within a DIC-density-based influence radius (stored as the matrix `B`; the historical script name refers to barycentric coordinates). It maps all snapshots to the selected FE surface nodes.

The script writes the following files next to the selected DIC CSV when saving is enabled:

| File | Contents |
| --- | --- |
| `barycentric_coordinates.mat` | Mapping weights `B` |
| `expResults.mat` | `expResults` containing mapped position/displacement histories and node indices, and the logical `nodeList` |

Check that the FE and DIC coordinate frames, node ordering, ROI and displacement signs are consistent. The mapping currently uses normalized snapshot indices (`linspace(0,1,nImages)`); verify actual synchronization with force/depth measurements for each dataset. Force and depth are supplied separately to the inverse analysis, not produced by this mapping script.

### 4. Identify material parameters by inverse FE analysis

Use [`inverse_FEA_anisotropic_indent.m`](lib/Parameter%20Identification/inverse_FEA_anisotropic_indent.m) as the recovered baseline optimizer. The final paper-specific variant must be selected and documented before the release.

```matlab
inverse_FEA_anisotropic_indent
```

Choose one of the following input modes:

- **Simulation Data:** Select `analysis/test_data.mat` and the corresponding synthetic reference test folder to investigate recovery of known parameters.
- **Experimental Data:** Select the MAT files containing `expResults`, `nodeList`, `weight_data` and `indenter_depth` (possibly distributed across multiple files). They must correspond to the same indentation test and load steps.

Review the selected mesh, material parameters, varied parameter names, starting point, constraints, objective weights and contact settings. The code includes Nelder–Mead (`fminsearch`) and Levenberg–Marquardt (`lsqnonlin`) optimization paths, with the latter selected in the recovered configuration. Each optimization iteration reruns FEBio and evaluates the force/displacement objective.

The recovered experimental branch converts mass readings in grams to force in mN and divides by four for its quarter-model convention. Confirm that this scaling, displacement sign, indenter geometry, and all units match the actual experiment and model. Do not reuse this convention for another geometry without checking it.

The recovered script displays convergence and force/deformation comparisons. Record the fitted parameters, objective components, optimizer exit status and configuration; a standardized results-export routine should be verified or added for the final release.

## Data and reproducibility

The source code alone is insufficient to reproduce the experimental results. The public release should provide, or link to, the exact data used for the paper and the corresponding software version.

| Required material | Release status / information to record |
| --- | --- |
| FE meshes | Recover exact mesh files and versions, including the 100 × 100 × 60 specimen mesh used in the paper; `mesh_2.mat`, `mesh_5.inp` and `coarse3_trueSize.mat` are not interchangeable by name. Confirm which belongs to each analysis. |
| TPU indentation tests | Recover large-indenter exp1/exp3 and small-indenter exp2/exp3 `expResults.mat` files, raw DIC exports, reference meshes and force/depth histories. |
| Parameter-space simulations | Recover or regenerate the exact run configurations, reference test IDs and the required run logs / processed results. |
| Uniaxial and biaxial analyses | Identify the final script revisions, input data, material calibration settings and corresponding results. |
| Paper figures | Identify the final scripts and data for each figure/panel, including the historical objective-space plots, and reproduce them using the pinned release. |

For each dataset or example, document its identifier, specimen geometry, indenter size, mesh revision, material model, parameter values and units, coordinate system, force/depth convention, DIC processing settings, input file names, and associated figure or table.

For the public release, add a dataset manifest and a figure-to-script table under `data/` and `paper/`, respectively. Keep a small validated example in the repository so a new user can test the entire workflow without first running the full parameter sweep. Publish larger permission-cleared research datasets with a persistent download link and checksum (for example, a DOI-backed research data archive), or use Git LFS when appropriate. Do not commit raw solver outputs indiscriminately.

## Known limitations

- The recovered snapshot contains absolute Windows paths, interactive GUI selections, and duplicate utility functions; these must be reconciled for a portable, reproducible release.
- The original MATLAB, FEBio, GIBBON and DIC tool versions and the final paper-specific scripts have not yet been established. The code has not been executed or validated end-to-end during this documentation review.
- The experimental-reference branch of `SensitivityAnalysis_anisotropic_main.m` is incomplete in the recovered snapshot.
- DIC-to-FE mapping depends on a consistent reference mesh, valid neighboring DIC samples, manual ROI selection and correct load-step synchronization.
- Objective normalization, nodal weights and Hessian-based uncertainty estimates depend on the data, parameter grid and numerical conditioning. Verify these settings for each study rather than assuming the defaults apply.

## Citation and acknowledgements

If you use this software in your research, please cite the associated publication and the specific software release (tag or commit) used for your analysis.

<!-- RELEASE TODO: insert the exact paper title, full author list, journal, year and DOI;
add a CITATION.cff with verified authors, software version, URL and archival DOI. -->

This work builds on the [indentify](https://github.com/SolavLab/indentify) project. Its earlier axisymmetric workflow is described in the [original preprint linked by indentify](https://engrxiv.org/preprint/view/2697).

We acknowledge the developers of [GIBBON](https://github.com/gibbonCode/GIBBON), [FEBio](https://febio.org/), the `DIC_matlab_tools` package, and [yamlmatlab](https://github.com/jerelbn/yamlmatlab). The recovered anisotropic indentation solver contains an attribution to Kevin Mattheus Moerman and the GIBBON contributors for the adapted sphere-indentation demo. Preserve the original copyright and license notices.

<!-- RELEASE TODO: confirm the complete research author/contributor list, affiliations,
DIC tool author attribution and upstream URL, funding and contact information. -->

## License

The recovered `indentify` source includes a GNU Affero General Public License, version 3 (AGPLv3), in its root [LICENSE](LICENSE) file. Retain that license and all applicable copyright notices when transferring the code. Verify the licensing and redistribution permissions for newly added code, external dependencies, experimental datasets and figures before public release. The license for the separately recovered `DIC_matlab_tools` archive has not been established; use it as a separate dependency unless its redistribution terms are confirmed.
