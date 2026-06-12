# The MRSA and the Moran

*A tragic tale of stochastic drift, household exposure, and antibiotic regret.*

This repository contains the simulation, figure-generating, algebra-checking, and teaching/demo code for a manuscript on within-host Moran process models of *Staphylococcus aureus* carriage under immigration, antibiotic pressure, stochastic drift, and niche-dependent selection.

## Project overview

This project asks a simple question with a surprisingly unclear answer:

**How long can MRSA, or another clinically important *S. aureus* lineage, persist after exposure, and what happens if antibiotics are later taken for an unrelated infection?**

To explore that question, we model within-host carriage as a finite-population Moran process. A host is represented as a fixed number of colonization sites. Each update step removes one cell and replaces it through immigration, clonal reproduction, or mutation, depending on the model. This lets us track how bacterial lineages are lost, rescued, reintroduced, or reshaped by selection.

The manuscript develops three related models:

1. a two-type model of MRSA and susceptible staphylococci;
2. an extension where some immigrants are resistant, allowing MRSA to be continually reintroduced;
3. a three-type model of hyperhemolytic, wild-type, and agr-defective *S. aureus* strains with niche-dependent fitness.

Together, these models examine how immigration, antibiotic exposure, stochastic drift, and niche-dependent selection affect bacterial persistence within a host.

## The backstory

This project started from a practical household exposure question. A close household contact developed MRSA after a minor injury, creating sustained exposure during the course of the infection. Later, during the same general period, an unrelated infection required antibiotics.

That raised the question that motivated the paper: after repeated exposure to MRSA, how long might MRSA persist silently, and could antibiotics for an unrelated infection change the probability or duration of carriage?

There was no clear clinical answer, so we built a model.

## Repository contents

### `all_figs_nice.R`

This is the main figure-generating script for the manuscript. It contains the stochastic simulations, deterministic mean-field approximations, and plotting code used to generate the paper figures.

The script includes:

* two-type Moran simulations for MRSA versus susceptible competitors;
* neutral decay simulations and analytic expectations;
* extinction-time simulations and Kaplan-Meier survival curves;
* antibiotic pulse simulations;
* resistant-immigration simulations;
* three-type niche-dependent simulations;
* deterministic mean-field comparisons;
* figure export to PDF and PNG.

This script is intended to be run from top to bottom. Some later figure blocks depend on objects created earlier in the script.

### `check_mrsa_math.m`

This MATLAB script checks the algebra used in the manuscript. It uses the Symbolic Math Toolbox to verify that derived equations simplify correctly, that approximations match their stated leading-order behavior, and that the three-type model is consistent with the two-type model in the appropriate limit.

It checks things like:

* the two-type transition probabilities and drift;
* neutral decay;
* off-antibiotic and on-antibiotic linearizations;
* resistant-immigration drift;
* the low-frequency fixed point;
* three-type drift expressions;
* conservation of total population size;
* reduction of the three-type model to the two-type case.

### `shiny_math_base_model.R`

This is an interactive Shiny app for the basic two-type Moran process. It visualizes a 10 × 10 population grid with MRSA and susceptible cells. Users can step through Moran updates manually or automatically and see how immigration, fitness, and antibiotics change the replacement probabilities and expected drift.

This app is meant for teaching and intuition-building rather than for producing manuscript results.

### `shiny_math_three_system.R`

This is an interactive Shiny app for the three-strain model. It visualizes competition among:

* hyperhemolytic strains,
* wild-type strains,
* agr-defective mutants.

The app compares abscess-like and systemic-like niche environments, where the fitness ranking reverses. It also shows how wild-type immigration and W-to-M mutation affect strain dynamics.

Like the two-type app, this is meant as a teaching and visualization tool.

## Running the manuscript figures

The main manuscript figures are generated from:

```r
source("all_figs_nice.R")
```

The script writes figures to:

```r
figures_new_model/
```

Required R packages include:

```r
install.packages(c(
  "ggplot2",
  "cowplot",
  "ggridges",
  "survival",
  "dplyr",
  "tidyr",
  "scales",
  "viridisLite"
))
```

The stochastic simulations use a fixed random seed for reproducibility. Because all blocks share one random-number stream, exact reproduction requires running the script in order from top to bottom.

Some figures, especially the extinction-time and survival-curve simulations, may take several minutes to run.

## Running the algebra checks

The algebra-checking script requires MATLAB with the Symbolic Math Toolbox.

Run:

```matlab
check_mrsa_math
```

The script prints PASS/FAIL checks to the console. A PASS means the corresponding manuscript derivation, simplification, or leading-order approximation matches the stated expression.

## Running the Shiny apps

For the two-type MRSA Moran explorer:

```r
shiny::runApp("shiny_math_base_model.R")
```

For the three-strain niche-dependent explorer:

```r
shiny::runApp("shiny_math_three_system.R")
```

Required R packages for the Shiny apps:

```r
install.packages(c("shiny", "ggplot2"))
```

## Manuscript

This repository accompanies the manuscript:

**Within-host Moran process models of *Staphylococcus aureus* carriage under immigration, antibiotic pressure, and niche-dependent selection**

## Notes

This is a mathematical and simulation-based modeling project. It is not a clinical prediction tool and should not be used to make individual medical decisions.

The goal is to clarify mechanisms: how stochastic loss, repeated exposure, immigration, antibiotics, and niche-dependent selection can change the persistence of bacterial lineages within a host.

## Citation

Citation information will be added once the manuscript is available.
