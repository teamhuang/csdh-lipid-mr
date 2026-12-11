# Circulating lipids and registry-defined subdural hemorrhage

Analysis code accompanying a two-cohort Mendelian randomization manuscript. The outcome files represent registry-defined SDH-related phenotypes. Neither analysis establishes an effect on chronic SDH or the safety of lipid-lowering treatment.

## Scope

This release contains the Python scripts and study-defined target panel membership (193 gene–rsID pairs). The panel CSV lists identifiers and group assignments only. Third-party GWAS rows, extracts, genotypes, LD matrices, harmonized SNP association tables, individual records, manuscript files and author declarations are held outside this repository.

Source data are obtained under the originating providers' access terms. The regional scripts reference the official [GLGC release](https://csg.sph.umich.edu/willer/public/glgc-lipids2021/), [FinnGen R13](https://www.finngen.fi/en/access_results), [NIH dbGaP MVP GIA analysis pha005819.1](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs002453.v1.p1), and [1000 Genomes Phase 3](https://www.internationalgenome.org/category/phase-3/). The supplementary ICH and apolipoprotein inputs are described in the manuscript. See the provider terms before redistributing any data.

## Run the regional analyses

Use Python 3.12 in a clean environment and run from this repository's root.

    python -m pip install -r requirements.txt
    python code/fetch_regions.py
    python code/fetch_mvp.py
    python code/target_v18.py --require-mvp
    python code/figures_v18.py --regional-only

Downloads are cached locally in inputs/ and analysis outputs are written to results/ and figures/. The target script rebuilds the signed LD panels and fits the reported regional estimators and 20,000-draw model calibration. Running without the regional-only flag also requires the separately supplied archived aggregate lipid and Willer analysis tables described in figures_v18.py. The regional scripts do not refit the archived genome-wide lipid estimates or recreate the historical matched-background analysis. The optional empirical-background script requires allele-resolved background inputs that are unavailable in this release and was not used for the manuscript's inference.

