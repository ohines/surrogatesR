# Replication code

This directory contains replication code for the paper "A Surrogate Study of Cognitive Function in Schizophrenia Patients".

## Simulation Study

TODO.

## Applied Aanalysis

### Data

Replication data is available from the [NIMH Data Archive](https://nda.nih.gov/).
To access the data, you will need to submit a data access request through the NIMH Data Archive portal.
The relevant permission group is "Database of Cognitive Training and Remediation Studies (DCTRS)"
and the collection is [DCTRS Collection 2091](https://dx.doi.org/10.15154/5m33-1e82).

A description of the data columns is available in `target/column_descriptions.txt`.

### Background

See the following for background on some of the cognitive tests of interest:

- bprs: [Brief Psychiatric Rating Scale](https://en.wikipedia.org/wiki/Brief_Psychiatric_Rating_Scale)
- wcst: [Wisconsin Card Sorting Test](https://en.wikipedia.org/wiki/Wisconsin_Card_Sorting_Test)
- fas: [Verbal fluency test](https://en.wikipedia.org/wiki/Verbal_fluency_test)
- sbs: Social Behavior Scale
- panss: [Positive and Negative Syndrome Scale](https://en.wikipedia.org/wiki/Positive_and_Negative_Syndrome_Scale)
- tmta: [Trail Making Test Part A](https://en.wikipedia.org/wiki/Trail_Making_Test)
- rses: [Rosenberg Self-Esteem Scale](https://en.wikipedia.org/wiki/Rosenberg_self-esteem_scale)

### Code

The code is structured as follows:

- `paper/clean_doctrs.R`: Script for initial data cleaning.
- `paper/analyse_doctrs.R`: Script for data analysis.
