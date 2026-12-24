# MultiScholaR <img src="https://img.shields.io/badge/Version-0.9.2-orange?style=for-the-badge" alt="Version 0.9.2">

<table>
<tr>
<td width="30%" valign="top" style="vertical-align: top; padding-right: 20px;">
  <img src="inst/shiny/www/MultiScholaR_v2.png" alt="MultiScholaR Banner" width="100%" style="max-height: 250px; object-fit: contain;">
  <br><br>
  <blockquote>
    <b>⚠️ Disclaimer:</b> <code>MultiScholaR</code> is under active development. The <b>end-to-end Multiomics GUI</b> supports Proteomics, Transcriptomics, Lipidomics and Metabolomics workflows, and the integration of data sets processed in the same project.
  </blockquote>
</td>
<td width="70%" valign="middle" style="vertical-align: middle;">

<!-- DRAFT (owner wording pass): the Overview and Key Features text below. -->
## Overview

**MultiScholaR** bridges the gap between complex multi-omics data and accessible, reproducible analysis. Unlike "black box" tools, it records each analysis and documents the methods behind each step in the application, so researchers can see the _how_ and _why_ behind their results.

**Key Features:**

- **Modular Architecture:** Flexible object-oriented design for easy tool integration.
- **Reproducibility:** Standardized workflows; each run writes an analysis record, and the results can be exported with a report.
- **Quality Control:** FDR thresholds, intensity filtering, and batch effect handling with several selectable options (RUV-III-C or, for transcriptomics, RUVSeq, with a calibrated number of factors, or a batch term in the statistical model, where the design allows).
- **Multi-Omics Integration:** combine proteomics, transcriptomics, lipidomics and metabolomics processed in one project (MOFA2).

</td>
</tr>
</table>

## Analysis Workflow

```mermaid
graph TD
    %% Proteomics
    subgraph Proteomics ["Proteomics Workflows"]
        DIA["DIA-NN"] --> Pep["Peptide Rollup (IQ)"]
        Pep --> ProtQC
        TMT["TMT / PD"] --> ProtQC
        LFQ["LFQ / FragPipe"] --> ProtQC

        ProtQC["QC & Normalization<br/>(RUV-IIIc / cyclic-loess)"] --> ProtDE["Differential Expression"]
        ProtDE --> ProtEnrich["Enrichment Analysis"]
        ProtEnrich --> ProtReport["Proteomics Report"]
    end

    %% Metabolomics
    subgraph Metabolomics ["Metabolomics Workflow"]
        MetInput["LC-MS / GC-MS"] --> MetQC["QC & Normalization<br/>(RUV-IIIc / cyclic-loess)"]
        MetQC --> MetDE["Differential Expression"]
        MetDE --> MetReport["Metabolomics Report"]
    end

    %% Lipidomics
    subgraph Lipidomics ["Lipidomics Workflow"]
        LipInput["LipidSearch / MS-Dial"] --> LipQC["QC & Normalization<br/>(RUV-IIIc / cyclic-loess)"]
        LipQC --> LipDE["Differential Expression"]
        LipDE --> LipReport["Lipidomics Report"]
    end

    %% Transcriptomics
    subgraph Transcriptomics ["Transcriptomics Workflow"]
        TrxInput["Gene counts"] --> TrxQC["Filtering & Normalization<br/>(TMM)"]
        TrxQC --> TrxDE["Differential Expression<br/>(edgeR, limma-voom or Wilcoxon; one is pre-selected for the design)"]
        TrxDE --> TrxReport["Transcriptomics Report"]
    end

    %% Multi-Omics Integration (the normalised matrices saved at each omic's Summary tab)
    ProtQC -.-> Integration["Multi-Omics Integration<br/>(MOFA2)"]
    MetQC -.-> Integration
    LipQC -.-> Integration
    TrxQC -.-> Integration

    %% Styling
    style Integration fill:#f3e5f5,stroke:#4a148c,stroke-width:2px
    style Pep fill:#fff3e0,stroke:#f57c00

    style ProtReport fill:#e8f5e9,stroke:#1b5e20
    style MetReport fill:#e8f5e9,stroke:#1b5e20
    style LipReport fill:#e8f5e9,stroke:#1b5e20
    style TrxReport fill:#e8f5e9,stroke:#1b5e20
```

## Getting Started

### 1. The application (recommended)

<!-- DRAFT (owner wording pass): this install section; the unverified items are marked below. -->

For a **code-free, interactive experience**, install the application. It carries its own R 4.6.1 and Python (for the MOFA2 integration), so no R or Python installation is needed; the Linux system requirements are listed below.

[![Download](https://img.shields.io/badge/Download-MultiScholaR_installers-blue?style=for-the-badge&logo=github)](https://github.com/APAF-bioinformatics/MultiScholaR/releases)

The installers for version 0.9.3 will be published as assets of the GitHub release for the tag `v0.9.3`, each with a SHA-256 checksum file beside it. TODO(owner): the v0.9.3 release, its asset names and the checksum files do not exist yet; they are created after the tag. Confirm the names and the upload route before the release commit.

- **Windows (x86_64):** download `MultiScholaR-Setup-0.9.3.exe` and run it. The installer is not code-signed, so Windows may show "Windows protected your PC": choose "More info", then "Run anyway". It installs for the current user (not for all users) and adds a Start menu shortcut named MultiScholaR.
- **Linux (x86_64):** download `MultiScholaR-0.9.3-linux-x86_64.tar.gz`, unpack it and run `install.sh` in the unpacked folder, as yourself (not as root). It installs for the current user and needs glibc 2.35 or later (Ubuntu 22.04, Debian 12, Fedora 36 and later) and the program `/usr/bin/which`.
- **macOS:** no build is provided.
- **Check your download:** compare the file's SHA-256 checksum with the checksum file beside it in the release (Windows PowerShell: `Get-FileHash -Algorithm SHA256 <file>`; Linux: `sha256sum -c <file>.sha256`). <!-- DRAFT: the Linux checksum file is written by the build (distributable.yml); the Windows checksum file is not verified. -->
- **System requirements:** TODO(owner): disk space and memory (RAM) needed, from the release run's memory evidence.
- **Test data:** TODO(owner): where reviewers find the test data to try the application.

The guided steps in the application lead through Import, Design, QC, Normalization, Differential analysis and Summary.

MultiScholaR works on one project at a time. To work on another project, press Start Analysis.

| Platform | Application | Proteomics DIA (DIA-NN, DIA with limpa) | All other workflows |
| :-- | :-- | :-- | :-- |
| Windows x86_64 | NSIS installer | yes | yes |
| Linux x86_64 | archive with `install.sh` | yes | yes |
| macOS | none | no | no |

### 2. Using the package from R (advanced)

The R Markdown workbooks of earlier versions are archived and not supported in this version; use the application. The package can be installed into your own R 4.6.0 or later (with Bioconductor 3.23); results are verified on R 4.6.1 only. The integration can also be run from R with the package's `integration*` functions (see `?integrationFindInputs`, and the limitations in `?integrationTrainModel`).

## How to cite

Please cite the release you used. The metadata are in `CITATION.cff` and `citation("MultiScholaR")`.

- Zenodo DOI: POST-TAG(owner): Zenodo version DOI and badge, added after the tag (the concept DOI of all versions may also be given here).
- Paper: TODO(owner): paper reference or link, or a "manuscript in preparation" line, or none.

## Supported Workflows

| Omics Type          | Methods Supported                                           | Key Features                                              |
| :------------------ | :---------------------------------------------------------- | :-------------------------------------------------------- |
| **Proteomics**      | DIA-NN, DIA with limpa, TMT-PD, LFQ-Fragpipe                | Peptide rollup (IQ), RUV-III-C and other selectable normalisation options, pathway enrichment, mixed-species FASTA files (one organism annotated and enriched) |
| **Transcriptomics** | Gene count tables                                           | Expression filtering, TMM normalisation, unwanted-variation removal (RUVSeq, optional), differential expression (edgeR, limma-voom or Wilcoxon rank-sum test: one is pre-selected for your design, and you can select another) |
| **Metabolomics**    | LC-MS, GC-MS (MS-Dial)                                      | Intensity QC, Internal Standard Normalization             |
| **Lipidomics**      | MS-Dial, LipidSearch                                        | QC & filtering             |
| **Integration**     | MOFA2                                                       | Shared factors across two or more omics processed in the same project (the Integration tabs); for each data set, pathway enrichment of the features that follow a factor: STRING for protein and gene data sets (your own STRING key), KEGG and Reactome for metabolite and lipid data sets |

## Contributors

The authors are listed in `CITATION.cff` and in the `Authors@R` field of `DESCRIPTION`. TODO(owner): contributor e-mail addresses in this README (keep or remove).

## License

MultiScholaR is licensed under the [GNU Lesser General Public License v3.0 or later (LGPL-3.0-or-later)](https://www.gnu.org/licenses/lgpl-3.0.en.html). See the `COPYING` and `COPYING.LESSER` files for the terms. The `LICENSE` file also names the parts under other licences (the reference mapping files under CC BY 4.0, and the functions derived from the MIT-licensed RUVIIIC package).

## Attributions

Derived from [ProteomeRiver](https://bitbucket.org/cmri-bioinformatics/proteomeriver/src/main/) (LGPLv3). Significant modifications by APAF-bioinformatics.
Parts of the code were written with AI assistance and are checked by the test suite and by review. TODO(owner): final wording, in agreement with the paper's AI-assistance statement.
