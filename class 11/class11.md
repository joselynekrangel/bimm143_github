# Class 11: AlphaFold Analysis


- [Background](#background)
- [1. HIV-PR Monomer](#1-hiv-pr-monomer)
  - [Read AF models](#read-af-models)
  - [RMSD](#rmsd)
  - [RMSF](#rmsf)
  - [Residue Conservation](#residue-conservation)
  - [AF Scores (pLDDT & PAE score
    plots)](#af-scores-plddt--pae-score-plots)
- [2. HIV-PR Dimer](#2-hiv-pr-dimer)
  - [Read AF models](#read-af-models-1)
  - [RMSD](#rmsd-1)
  - [RMSF](#rmsf-1)
  - [Residue Conservation](#residue-conservation-1)
  - [pLDDT & PAE score plots](#plddt--pae-score-plots)
- [3. My Find-A-Gene Sequence](#3-my-find-a-gene-sequence)
  - [Read AF models](#read-af-models-2)
  - [RMSD](#rmsd-2)
  - [RMSF](#rmsf-2)
  - [Residue Conservation](#residue-conservation-2)
  - [pLDDT & PAE score plots](#plddt--pae-score-plots-1)

## Background

We ran 3 AlphaFold2 predictions,

- HIV-PR_monomer
- HIV-PR_dimer
- My find-a-gene protein sequence

Here we analyze the resulting models and make some diagnostic plots that
inform on model reliability.

## 1. HIV-PR Monomer

### Read AF models

``` r
list.files(path="HIVPr_monomer_94b5b/",
           full.names = FALSE,
           pattern=".pdb")
```

    [1] "HIVPr_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb"
    [2] "HIVPr_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb"
    [3] "HIVPr_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb"
    [4] "HIVPr_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb"
    [5] "HIVPr_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb"

``` r
pdb_files <- list.files(path="HIVPr_monomer_94b5b/",
                        full.names = TRUE, 
                        pattern=".pdb")

basename(pdb_files)
```

    [1] "HIVPr_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb"
    [2] "HIVPr_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb"
    [3] "HIVPr_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb"
    [4] "HIVPr_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb"
    [5] "HIVPr_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb"

``` r
library(bio3d)

pdbs <- pdbaln(pdb_files, fit=TRUE, exefile="msa")
```

    Reading PDB files:
    HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb
    HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb
    HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb
    HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb
    HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 2   name: HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 3   name: HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 4   name: HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb 
    pdb/seq: 5   name: HIVPr_monomer_94b5b//HIVPr_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb 

``` r
pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]HIVPr_mono   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]HIVPr_mono   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]HIVPr_mono   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]HIVPr_mono   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]HIVPr_mono   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .        99 
    [Truncated_Name:1]HIVPr_mono   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]HIVPr_mono   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]HIVPr_mono   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]HIVPr_mono   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]HIVPr_mono   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ************************************************* 
                                  51        .         .         .         .        99 

    Call:
      pdbaln(files = pdb_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 99 position columns (99 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

Calculate the RMSD of all models to each other (i.e pairwise RMSD)

``` r
rd <- rmsd(pdbs, fit=T)
```

    Warning in rmsd(pdbs, fit = T): No indices provided, using the 99 non NA positions

``` r
range(rd)
```

    [1] 0.000 1.239

and make a heatmap display:

``` r
library(pheatmap)

colnames(rd) <- paste0("m",1:5)
rownames(rd) <- paste0("m",1:5)
pheatmap(rd)
```

![](class11_files/figure-commonmark/unnamed-chunk-6-1.png)

### RMSF

Calculate RMSF - how far apart each amino-acid is accross all 5
AlphaFold models.

``` r
rf <- rmsf(pdbs$xyz)

plotb3(rf, sse=pdbs)
```

    Warning in plotb3(rf, sse = pdbs): Length of input 'sse' does not equal the
    length of input 'x'; Ignoring 'sse'

``` r
abline(v=100, col="hotpink", ylab="RMSF")
```

![](class11_files/figure-commonmark/unnamed-chunk-7-1.png)

### Residue Conservation

Read the AF MSA

``` r
aln_file <- list.files(path="HIVPr_monomer_94b5b/",
                       pattern=".a3m$",
                        full.names = TRUE)
#aln_file
aln <- read.fasta(aln_file[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"

We can score residue conservation in the alignment with the conserv()
function.

``` r
sim <- conserv(aln)
```

Plot this conservation result:

``` r
plot(sim, typ="h")
```

![](class11_files/figure-commonmark/unnamed-chunk-10-1.png)

``` r
con <- consensus(aln, cutoff = 0.9)
con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

For a final visualization of these functionally important sites we can
map this conservation score to the Occupancy column of a PDB file for
viewing in molecular viewer programs such as Mol\*, PyMol, VMD, chimera
etc.

``` r
m1.pdb <- read.pdb(pdb_files[1])
occ <- vec2resno(sim[1:99], m1.pdb$atom$resno)
write.pdb(m1.pdb, o=occ, file="m1_conserv.pdb")
```

### AF Scores (pLDDT & PAE score plots)

The pLDDT scores are stored in the PDB models “B-Factor” col and in a
separate JSON format file in the results directory. We can use either:

``` r
plotb3(pdbs$b[1,], typ="l", lwd=2, sse=pdbs)
```

    Warning in plotb3(pdbs$b[1, ], typ = "l", lwd = 2, sse = pdbs): Length of input
    'sse' does not equal the length of input 'x'; Ignoring 'sse'

``` r
points(pdbs$b[2,], typ="l", col="red")
points(pdbs$b[3,], typ="l", col="blue")
points(pdbs$b[4,], typ="l", col="darkgreen")
points(pdbs$b[5,], typ="l", col="orange")
abline(v=100, col="gray")
```

![](class11_files/figure-commonmark/unnamed-chunk-13-1.png)

``` r
#plot(m1.pdb$atom$b[m1.pdb$calpha], type="h")
```

``` r
library(jsonlite)

monomer_json <- list.files(
  path="HIVPr_monomer_94b5b/",
  pattern="\\.json$",
  full.names=TRUE
)

basename(monomer_json)
```

    [1] "config.json"                                                             
    [2] "HIVPr_monomer_94b5b_predicted_aligned_error_v1.json"                     
    [3] "HIVPr_monomer_94b5b_scores_rank_001_alphafold2_ptm_model_4_seed_000.json"
    [4] "HIVPr_monomer_94b5b_scores_rank_002_alphafold2_ptm_model_5_seed_000.json"
    [5] "HIVPr_monomer_94b5b_scores_rank_003_alphafold2_ptm_model_3_seed_000.json"
    [6] "HIVPr_monomer_94b5b_scores_rank_004_alphafold2_ptm_model_1_seed_000.json"
    [7] "HIVPr_monomer_94b5b_scores_rank_005_alphafold2_ptm_model_2_seed_000.json"

``` r
monomer_score_file <- monomer_json[
  grepl("scores_rank_001|rank_001.*scores",
        basename(monomer_json))
][1]

monomer_scores <- jsonlite::fromJSON(monomer_score_file)

names(monomer_scores)
```

    [1] "plddt"   "max_pae" "pae"     "ptm"    

``` r
monomer_pae <- as.matrix(
  monomer_scores$pae
)

image(
  monomer_pae,
  col=rev(heat.colors(50)),
  main="HIV-PR Monomer PAE",
  xlab="Residue",
  ylab="Residue"
)
```

![](class11_files/figure-commonmark/unnamed-chunk-14-1.png)

## 2. HIV-PR Dimer

### Read AF models

``` r
list.files(path="HIVPr_dimer_23119",
           full.names=FALSE,
           pattern="\\.pdb$")
```

    [1] "HIVPr_dimer_23119_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb"
    [2] "HIVPr_dimer_23119_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb"
    [3] "HIVPr_dimer_23119_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb"
    [4] "HIVPr_dimer_23119_unrelaxed_rank_004_alphafold2_multimer_v3_model_3_seed_000.pdb"
    [5] "HIVPr_dimer_23119_unrelaxed_rank_005_alphafold2_multimer_v3_model_2_seed_000.pdb"

``` r
dimer_files <- list.files(path="HIVPr_dimer_23119",
                          full.names=TRUE,
                          pattern="\\.pdb$")

basename(dimer_files)
```

    [1] "HIVPr_dimer_23119_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb"
    [2] "HIVPr_dimer_23119_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb"
    [3] "HIVPr_dimer_23119_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb"
    [4] "HIVPr_dimer_23119_unrelaxed_rank_004_alphafold2_multimer_v3_model_3_seed_000.pdb"
    [5] "HIVPr_dimer_23119_unrelaxed_rank_005_alphafold2_multimer_v3_model_2_seed_000.pdb"

``` r
dimer_pdbs <- pdbaln(dimer_files, fit=TRUE,
                     exefile="msa")
```

    Reading PDB files:
    HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb
    HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb
    HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb
    HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_004_alphafold2_multimer_v3_model_3_seed_000.pdb
    HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_005_alphafold2_multimer_v3_model_2_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb 
    pdb/seq: 2   name: HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb 
    pdb/seq: 3   name: HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb 
    pdb/seq: 4   name: HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_004_alphafold2_multimer_v3_model_3_seed_000.pdb 
    pdb/seq: 5   name: HIVPr_dimer_23119/HIVPr_dimer_23119_unrelaxed_rank_005_alphafold2_multimer_v3_model_2_seed_000.pdb 

``` r
dimer_pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]HIVPr_dime   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]HIVPr_dime   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]HIVPr_dime   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]HIVPr_dime   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]HIVPr_dime   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]HIVPr_dime   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:2]HIVPr_dime   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:3]HIVPr_dime   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:4]HIVPr_dime   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:5]HIVPr_dime   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101        .         .         .         .         150 
    [Truncated_Name:1]HIVPr_dime   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:2]HIVPr_dime   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:3]HIVPr_dime   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:4]HIVPr_dime   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:5]HIVPr_dime   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
                                   ************************************************** 
                                 101        .         .         .         .         150 

                                 151        .         .         .         .       198 
    [Truncated_Name:1]HIVPr_dime   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]HIVPr_dime   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]HIVPr_dime   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]HIVPr_dime   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]HIVPr_dime   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ************************************************ 
                                 151        .         .         .         .       198 

    Call:
      pdbaln(files = dimer_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 198 position columns (198 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

``` r
dimer_rd <- rmsd(dimer_pdbs, fit=TRUE)
```

    Warning in rmsd(dimer_pdbs, fit = TRUE): No indices provided, using the 198 non NA positions

``` r
range(dimer_rd)
```

    [1]  0.000 11.596

``` r
colnames(dimer_rd) <- paste0("m", 1:5)
rownames(dimer_rd) <- paste0("m", 1:5)

pheatmap(dimer_rd)
```

![](class11_files/figure-commonmark/unnamed-chunk-16-1.png)

### RMSF

``` r
rf <- rmsf(pdbs$xyz)

plotb3(rf, sse=pdbs)
```

    Warning in plotb3(rf, sse = pdbs): Length of input 'sse' does not equal the
    length of input 'x'; Ignoring 'sse'

``` r
abline(v=100, col="hotpink", ylab="RMSF")
```

![](class11_files/figure-commonmark/unnamed-chunk-17-1.png)

### Residue Conservation

``` r
dimer_aln_file <- list.files(
  path="HIVPr_dimer_23119",
  pattern="\\.a3m$",
  full.names=TRUE
)

dimer_aln_file
```

    [1] "HIVPr_dimer_23119/HIVPr_dimer_23119.a3m"

``` r
dimer_aln <- read.fasta(
  dimer_aln_file[1],
  to.upper=TRUE
)
```

    [1] " ** Duplicated sequence id's: 101 **"
    [2] " ** Duplicated sequence id's: 101 **"

``` r
dimer_sim <- conserv(dimer_aln)

plot(dimer_sim, type="h")
```

![](class11_files/figure-commonmark/unnamed-chunk-19-1.png)

``` r
dimer_con <- consensus(dimer_aln, cutoff=0.9)

dimer_con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

### pLDDT & PAE score plots

``` r
plotb3(dimer_pdbs$b[1,],
       typ="l",
       lwd=2)

points(dimer_pdbs$b[2,], typ="l", col="red")
points(dimer_pdbs$b[3,], typ="l", col="blue")
points(dimer_pdbs$b[4,], typ="l", col="darkgreen")
points(dimer_pdbs$b[5,], typ="l", col="orange")

abline(v=99.5, col="gray")
```

![](class11_files/figure-commonmark/unnamed-chunk-21-1.png)

``` r
library(jsonlite)

monomer_json <- list.files(
  path="HIVPr_monomer_94b5b/",
  pattern="\\.json$",
  full.names=TRUE
)

basename(monomer_json)
```

    [1] "config.json"                                                             
    [2] "HIVPr_monomer_94b5b_predicted_aligned_error_v1.json"                     
    [3] "HIVPr_monomer_94b5b_scores_rank_001_alphafold2_ptm_model_4_seed_000.json"
    [4] "HIVPr_monomer_94b5b_scores_rank_002_alphafold2_ptm_model_5_seed_000.json"
    [5] "HIVPr_monomer_94b5b_scores_rank_003_alphafold2_ptm_model_3_seed_000.json"
    [6] "HIVPr_monomer_94b5b_scores_rank_004_alphafold2_ptm_model_1_seed_000.json"
    [7] "HIVPr_monomer_94b5b_scores_rank_005_alphafold2_ptm_model_2_seed_000.json"

``` r
monomer_score_file <- monomer_json[
  grepl("scores_rank_001|rank_001.*scores",
        basename(monomer_json))
][1]

monomer_scores <- jsonlite::fromJSON(monomer_score_file)

names(monomer_scores)
```

    [1] "plddt"   "max_pae" "pae"     "ptm"    

``` r
monomer_pae <- as.matrix(
  monomer_scores$pae
)

image(
  monomer_pae,
  col=rev(heat.colors(50)),
  main="HIV-PR Monomer PAE",
  xlab="Residue",
  ylab="Residue"
)
```

![](class11_files/figure-commonmark/unnamed-chunk-22-1.png)

## 3. My Find-A-Gene Sequence

### Read AF models

``` r
list.dirs(path="RBP4_daf68", recursive=FALSE)
```

    [1] "RBP4_daf68/RBP4_daf68_env"

``` r
rbp4_path <- "RBP4_daf68"

list.files(path=rbp4_path,
           full.names=FALSE,
           pattern="\\.pdb$")
```

    [1] "RBP4_daf68_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb"
    [2] "RBP4_daf68_unrelaxed_rank_002_alphafold2_ptm_model_2_seed_000.pdb"
    [3] "RBP4_daf68_unrelaxed_rank_003_alphafold2_ptm_model_4_seed_000.pdb"
    [4] "RBP4_daf68_unrelaxed_rank_004_alphafold2_ptm_model_5_seed_000.pdb"
    [5] "RBP4_daf68_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb"

``` r
rbp4_files <- list.files(
  path=rbp4_path,
  full.names=TRUE,
  pattern="\\.pdb$"
)

basename(rbp4_files)
```

    [1] "RBP4_daf68_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb"
    [2] "RBP4_daf68_unrelaxed_rank_002_alphafold2_ptm_model_2_seed_000.pdb"
    [3] "RBP4_daf68_unrelaxed_rank_003_alphafold2_ptm_model_4_seed_000.pdb"
    [4] "RBP4_daf68_unrelaxed_rank_004_alphafold2_ptm_model_5_seed_000.pdb"
    [5] "RBP4_daf68_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb"

``` r
rbp4_pdbs <- pdbaln(
  rbp4_files,
  fit=TRUE,
  exefile="msa"
)
```

    Reading PDB files:
    RBP4_daf68/RBP4_daf68_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb
    RBP4_daf68/RBP4_daf68_unrelaxed_rank_002_alphafold2_ptm_model_2_seed_000.pdb
    RBP4_daf68/RBP4_daf68_unrelaxed_rank_003_alphafold2_ptm_model_4_seed_000.pdb
    RBP4_daf68/RBP4_daf68_unrelaxed_rank_004_alphafold2_ptm_model_5_seed_000.pdb
    RBP4_daf68/RBP4_daf68_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: RBP4_daf68/RBP4_daf68_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 2   name: RBP4_daf68/RBP4_daf68_unrelaxed_rank_002_alphafold2_ptm_model_2_seed_000.pdb 
    pdb/seq: 3   name: RBP4_daf68/RBP4_daf68_unrelaxed_rank_003_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 4   name: RBP4_daf68/RBP4_daf68_unrelaxed_rank_004_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 5   name: RBP4_daf68/RBP4_daf68_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb 

``` r
rbp4_pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]RBP4_daf68   MKWVWALLLLAALGSGRAERDCRVSSFRVKENFDKARFSGTWYAMAKKDP
    [Truncated_Name:2]RBP4_daf68   MKWVWALLLLAALGSGRAERDCRVSSFRVKENFDKARFSGTWYAMAKKDP
    [Truncated_Name:3]RBP4_daf68   MKWVWALLLLAALGSGRAERDCRVSSFRVKENFDKARFSGTWYAMAKKDP
    [Truncated_Name:4]RBP4_daf68   MKWVWALLLLAALGSGRAERDCRVSSFRVKENFDKARFSGTWYAMAKKDP
    [Truncated_Name:5]RBP4_daf68   MKWVWALLLLAALGSGRAERDCRVSSFRVKENFDKARFSGTWYAMAKKDP
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]RBP4_daf68   EGLFLQDNIVAEFSVDETGQMSATAKGRVRLLNNWDVCADMVGTFTDTED
    [Truncated_Name:2]RBP4_daf68   EGLFLQDNIVAEFSVDETGQMSATAKGRVRLLNNWDVCADMVGTFTDTED
    [Truncated_Name:3]RBP4_daf68   EGLFLQDNIVAEFSVDETGQMSATAKGRVRLLNNWDVCADMVGTFTDTED
    [Truncated_Name:4]RBP4_daf68   EGLFLQDNIVAEFSVDETGQMSATAKGRVRLLNNWDVCADMVGTFTDTED
    [Truncated_Name:5]RBP4_daf68   EGLFLQDNIVAEFSVDETGQMSATAKGRVRLLNNWDVCADMVGTFTDTED
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101        .         .         .         .         150 
    [Truncated_Name:1]RBP4_daf68   PAKFKMKYWGVASFLQKGNDDHWIVDTDYDTYAVQYSCRLLNLDGTCADS
    [Truncated_Name:2]RBP4_daf68   PAKFKMKYWGVASFLQKGNDDHWIVDTDYDTYAVQYSCRLLNLDGTCADS
    [Truncated_Name:3]RBP4_daf68   PAKFKMKYWGVASFLQKGNDDHWIVDTDYDTYAVQYSCRLLNLDGTCADS
    [Truncated_Name:4]RBP4_daf68   PAKFKMKYWGVASFLQKGNDDHWIVDTDYDTYAVQYSCRLLNLDGTCADS
    [Truncated_Name:5]RBP4_daf68   PAKFKMKYWGVASFLQKGNDDHWIVDTDYDTYAVQYSCRLLNLDGTCADS
                                   ************************************************** 
                                 101        .         .         .         .         150 

                                 151        .         .         .         .         200 
    [Truncated_Name:1]RBP4_daf68   YSFVFSRDPNGLPPEAQKIVRQRQEELCLARQYRLIVHNGYCDGRSERNL
    [Truncated_Name:2]RBP4_daf68   YSFVFSRDPNGLPPEAQKIVRQRQEELCLARQYRLIVHNGYCDGRSERNL
    [Truncated_Name:3]RBP4_daf68   YSFVFSRDPNGLPPEAQKIVRQRQEELCLARQYRLIVHNGYCDGRSERNL
    [Truncated_Name:4]RBP4_daf68   YSFVFSRDPNGLPPEAQKIVRQRQEELCLARQYRLIVHNGYCDGRSERNL
    [Truncated_Name:5]RBP4_daf68   YSFVFSRDPNGLPPEAQKIVRQRQEELCLARQYRLIVHNGYCDGRSERNL
                                   ************************************************** 
                                 151        .         .         .         .         200 

                                 201 
    [Truncated_Name:1]RBP4_daf68   L
    [Truncated_Name:2]RBP4_daf68   L
    [Truncated_Name:3]RBP4_daf68   L
    [Truncated_Name:4]RBP4_daf68   L
    [Truncated_Name:5]RBP4_daf68   L
                                   * 
                                 201 

    Call:
      pdbaln(files = rbp4_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 201 position columns (201 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

``` r
rbp4_rd <- rmsd(rbp4_pdbs, fit=TRUE)
```

    Warning in rmsd(rbp4_pdbs, fit = TRUE): No indices provided, using the 201 non NA positions

``` r
range(rbp4_rd)
```

    [1] 0.000 1.896

``` r
colnames(rbp4_rd) <- paste0("m", 1:5)
rownames(rbp4_rd) <- paste0("m", 1:5)

pheatmap(rbp4_rd)
```

![](class11_files/figure-commonmark/unnamed-chunk-25-1.png)

### RMSF

``` r
rbp4_rf <- rmsf(rbp4_pdbs$xyz)

plotb3(rbp4_rf)
```

![](class11_files/figure-commonmark/unnamed-chunk-26-1.png)

### Residue Conservation

``` r
rbp4_aln_file <- list.files(
  path=rbp4_path,
  pattern="\\.a3m$",
  full.names=TRUE
)

rbp4_aln_file
```

    [1] "RBP4_daf68/RBP4_daf68.a3m"

``` r
rbp4_aln <- read.fasta(
  rbp4_aln_file[1],
  to.upper=TRUE
)
```

    [1] " ** Duplicated sequence id's: 101 **"

``` r
rbp4_sim <- conserv(rbp4_aln)

plot(rbp4_sim, type="h")
```

![](class11_files/figure-commonmark/unnamed-chunk-27-1.png)

``` r
rbp4_con <- consensus(rbp4_aln, cutoff=0.9)

rbp4_con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [145] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [163] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [181] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [199] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [217] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [235] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [253] "-"

### pLDDT & PAE score plots

``` r
plotb3(rbp4_pdbs$b[1,],
       typ="l",
       lwd=2)

points(rbp4_pdbs$b[2,], typ="l", col="red")
points(rbp4_pdbs$b[3,], typ="l", col="blue")
points(rbp4_pdbs$b[4,], typ="l", col="darkgreen")
points(rbp4_pdbs$b[5,], typ="l", col="orange")
```

![](class11_files/figure-commonmark/unnamed-chunk-29-1.png)

``` r
library(jsonlite)


rbp4_json <- list.files(
  path="RBP4_daf68",
  pattern="\\.json$",
  full.names=TRUE
)


basename(rbp4_json)
```

    [1] "config.json"                                                    
    [2] "RBP4_daf68_predicted_aligned_error_v1.json"                     
    [3] "RBP4_daf68_scores_rank_001_alphafold2_ptm_model_3_seed_000.json"
    [4] "RBP4_daf68_scores_rank_002_alphafold2_ptm_model_2_seed_000.json"
    [5] "RBP4_daf68_scores_rank_003_alphafold2_ptm_model_4_seed_000.json"
    [6] "RBP4_daf68_scores_rank_004_alphafold2_ptm_model_5_seed_000.json"
    [7] "RBP4_daf68_scores_rank_005_alphafold2_ptm_model_1_seed_000.json"

``` r
rbp4_score_file <- rbp4_json[
  grepl("scores_rank_001|rank_001.*scores",
        basename(rbp4_json))
][1]


rbp4_scores <- jsonlite::fromJSON(rbp4_score_file)


names(rbp4_scores)
```

    [1] "plddt"   "max_pae" "pae"     "ptm"    

``` r
rbp4_pae <- if (!is.null(rbp4_scores$pae)) {
  as.matrix(rbp4_scores$pae)
} else {
  as.matrix(rbp4_scores$predicted_aligned_error)
}


image(
  rbp4_pae,
  col=rev(heat.colors(50)),
  main="Human RBP4 PAE",
  xlab="Residue",
  ylab="Residue"
)
```

![](class11_files/figure-commonmark/unnamed-chunk-30-1.png)
