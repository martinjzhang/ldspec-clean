# LDSPEC (clean version)
LDSPEC (LD SNP-pair effect correlation regression) is a method for estimating the correlation of causal disease effect sizes for pairs of nearby SNPs, depending on their functional annotations. 
This repository supersedes the original repository https://github.com/martinjzhang/LDSPEC and contains a cleaned version of the code, with test data and notebook outputs removed. 

### Reference
- Publication: [Zhang, et al. "Correlations between causal effect sizes of proximal SNPs vary with functional annotations and implicate stabilizing selection"](https://www.nature.com/articles/s41588-026-02712-w), Nature Genetics, 2026.
- Preprint: [Zhang, et al. "Pervasive correlations between causal disease effects of proximal SNPs vary with functional annotations and implicate stabilizing selection"](https://pubmed.ncbi.nlm.nih.gov/38106023/), preprint, 2023.

### Versions
- [v0.0.4](https://github.com/martinjzhang/LDSPEC/tree/v0.0.4): beta version accompanying the initial submission. 

### Code and data for the paper
See [experiments](https://github.com/martinjzhang/LDSPEC/tree/main/experiments) for more details. Data are at [figshare](https://figshare.com/projects/LD_SNP-pair_effect_correlation_regression_LDSPEC_/188052). 
- Download [baseline-SP annotations](https://figshare.com/articles/dataset/LDSPEC_data_release_120223/24716877) (165 single-SNP annotations and 136 SNP-pair annotations, 14,820,648 imputed SNPs).
- Download corresponding [LD scores and directional LD scores](https://figshare.com/articles/dataset/LDSPEC_data_release_120223_ldscore/24716901) (14,820,648 imputed SNPs)
- Download [GWAS summary statistics](https://figshare.com/articles/dataset/LDSPEC_data_release_120223_sumstats/24716952) for 70 UK Biobank diseases/traits (14,820,648 imputed SNPs).

## Using LDSPEC
### Installation 

    git clone https://github.com/martinjzhang/ldspec-clean.git 
    cd ldspec-clean
    pip install -e .

### Usage
Please check out this [self-contained example](https://github.com/martinjzhang/ldspec-clean/blob/main/experiments/job.example/readme.md) for steps of LDSPEC and inputs and outputs in each step. 

LDSPEC consists of many steps and may be tricky to run. We are working hard to make it more user-friendly. Let us know if you have any questions or suggestions for the software.

## Contact
- Martin Zhang (martinzh@andrew.cmu.edu).  
