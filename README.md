# scpdata-bubis2025

Reanalysis of **"Challenging the Astral mass analyzer to quantify up to 5,300 proteins**
**per single cell at unseen accuracy to uncover cellular heterogeneity"** by Bubis _et al._ \[[link](https://doi.org/10.1038/s41592-024-02559-1)\]
in R using the [SCP](https://github.com/UCLouvain-CBIO/scp/) package and [scplainer](https://uclouvain-cbio.github.io/scp/articles/scp_data_modelling.html).
Data from 33 hPS and TE cells converted to reusable
[QFeatures](https://uclouvain-cbio.github.io/scp/articles/QFeatures_nutshell.html).

## Data

Original data was retrieved from [PRIDE](https://www.ebi.ac.uk/pride/) via:
- [PXD049412](https://www.ebi.ac.uk/pride/archive/projects/PXD049412)
- [PXD064564](https://www.ebi.ac.uk/pride/archive/projects/PXD064564)

Spectronaut exported reports were `xz`-compressed and stored in `data/`.

This repository contains all result files from PRIDE, however only a fraction was
finally used: **Data from 33 hPS and TE cells as showcased by Bubis _et al._ in**
**[Figure 5](https://www.nature.com/articles/s41592-024-02559-1/figures/5).**

## Code

Reanalysis code is available in `pxd064564.R` \[[link](pxd064564.R)\] with utility functions loaded from
`lib/util.R` \[[link](lib/util.R)\]. Reanalysis first reproduces the results from [Figure 5](https://www.nature.com/articles/s41592-024-02559-1/figures/5)
of the manuscript using the authors' proposed methodology. Reanalysis was then furthermore
performed with scplainer. Reanalysis includes data using match-between-runs (MBR)
as showcased in the publication (protein-level), as well as data without MBR
(peptide- and protein-level, not shown in manuscript).

Additional example code for other result files is given in `pxd049412.R` \[[link](pxd049412.R)\].

## QFeatures

QFeatures objects are saved as `rds` files in `qfeatures/`.

| Filename                  | Shown in Manuscript | MBR | Peptides | Proteins |
|:--------------------------|:--------------------|:----|:---------|:---------|
| `bubis2025_fig5_data.rds` | yes                 | yes | no       | yes      |
| `bubis2025_peptides.rds`  | no                  | no  | yes      | no       |
| `bubis2025_proteins.rds`  | no                  | no  | no       | yes      |

## Reanalysis

<details><summary>Expand to show all figures!</summary>
<br>

### Protein-level, MBR

**Original figure from publication:**

![](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41592-024-02559-1/MediaObjects/41592_2024_2559_Fig5_HTML.png)

**Reproduced PCA using SCP:**

![](figures/MBR/mbr1.svg)

**Reproduced UMAP using SCP:**

![](figures/MBR/mbr2.svg)

**APCA using scplainer:**

![](figures/MBR/mbr8.svg)

**t-SNE using scplainer APCA:**

![](figures/MBR/mbr9.svg)

**Differential Abundance using scplainer:**

![](figures/MBR/mbr7.png)

### Protein-level, no MBR

**APCA using scplainer:**

![](figures/noMBR/proteins/proteins6.svg)

**t-SNE using scplainer APCA:**

![](figures/noMBR/proteins/proteins7.svg)

**Differential Abundance using scplainer:**

![](figures/noMBR/proteins/proteins5.png)

### Peptide-level, no MBR

**APCA using scplainer:**

![](figures/noMBR/peptides/peptides6.svg)

**t-SNE using scplainer APCA:**

![](figures/noMBR/peptides/peptides7.svg)

**Differential Abundance using scplainer:**

![](figures/noMBR/peptides/peptides5.png)

</details>

## Citing

If you are using data from Bubis _et al._ please cite the following publication:
- [Challenging the Astral mass analyzer to quantify up to 5,300 proteins per single cell at unseen accuracy to uncover cellular heterogeneity](https://doi.org/10.1038/s41592-024-02559-1)
  ```
  Challenging the Astral mass analyzer to quantify up to 5,300 proteins per single cell at unseen accuracy to uncover cellular heterogeneity
  Julia A. Bubis, Tabiwang N. Arrey, Eugen Damoc, Bernard Delanghe, Jana Slovakova, Theresa M. Sommer, Harunobu Kagawa, Peter Pichler, Nicolas Rivron, Karl Mechtler, and Manuel Matzinger
  Nature Methods 2025 22 (510–519)
  DOI: 10.1038/s41592-024-02559-1
  ```

## License

- [MIT](https://github.com/hgb-bin-proteomics/scpdata-bubis2025/blob/master/LICENSE)

## Contact

- [micha.birklbauer@fh-hagenberg.at](mailto:micha.birklbauer@fh-hagenberg.at)
