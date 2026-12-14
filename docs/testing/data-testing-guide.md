# MultiScholaR test build: a guide for testers

This build is for testing MultiScholaR on public data before release. It is the normal application, with the
**Integration module** (combining several omics with MOFA2) and the **RUV design panel** (choices for removing unwanted
variation, on each omic's Normalization tab) on for everyone. The test setting below switches on only the test features
that are still hidden (at present, the batch choices of the RUV panel, shown when your design has a batch column).

## 1. Install

**Linux** (Ubuntu 22.04 or newer, Debian 12 or newer, Fedora 36 or newer; no administrator rights needed)

1. Download `MultiScholaR-<version>-linux-x86_64.tar.gz` and unpack it: `tar -xzf MultiScholaR-<version>-linux-x86_64.tar.gz`
2. In the unpacked folder run `./install.sh`. It installs into `~/.local/share/multischolar/<version>` and adds
   MultiScholaR to your applications menu.
3. If it says `/usr/bin/which` is missing, install it (Fedora: `sudo dnf install which`; Arch: `sudo pacman -S which`)
   and run `./install.sh` again.
4. To remove it: `~/.local/share/multischolar/<version>/uninstall.sh`.

**Windows** (Windows 10 or 11, 64-bit; no administrator rights needed)

1. Download `MultiScholaR-Setup-<version>.exe` and double-click it. It installs for your user only and adds a
   Start-menu entry.
2. The installer is not signed yet, so Windows may show "Windows protected your PC". Click **More info**, then
   **Run anyway**.
3. To remove it: Settings, Apps, MultiScholaR, Uninstall.

Nothing is downloaded when the application starts; everything it needs is inside the installation.

## 2. Switch on the test features

The test setting is the environment variable `MULTISCHOLAR_TEST_FEATURES=1`. When it is on, the window title ends with
**(test features on)** and the RUV panel on each omic's Normalization tab also shows the batch choices (when your design has a batch column). The RUV panel
itself and the Integration tile are on for everyone and need no setting. Any other value, or no value, means off.

- **Linux, once:** start from a terminal: `MULTISCHOLAR_TEST_FEATURES=1 ~/.local/share/multischolar/<version>/multischolar`
- **Linux, always:** add the line `export MULTISCHOLAR_TEST_FEATURES=1` to `~/.profile`, log out and in again, then
  start from the menu. To switch off, remove the line.
- **Windows:** open PowerShell and run `setx MULTISCHOLAR_TEST_FEATURES 1`, then start MultiScholaR from the Start menu
  (close it first if it is running). To switch off: `setx MULTISCHOLAR_TEST_FEATURES 0`.

On Linux computers that can run each step under a memory limit (systemd, kernel 6.12 or newer), the test setting runs
steps without that limit. This is expected for the test build.

## 3. Where your projects and results go

- **Your project:** on the first page you choose a *Project Output Directory* (your home folder, unless you change it;
  on Windows `C:/Users/<your name>/MultiScholaR`, see section 4.1 [CHECK: kit-374]) and an *experiment label*.
  MultiScholaR creates a folder `<directory>/<label>` and writes everything for that project inside it: the results tables, figures, reports and the saved sessions.
- **On Windows keep this path short**, for example `C:\MSR\study1`. With Windows' default settings, project paths longer
  than about 75 characters can make a step stop with a message that a path is too long. MultiScholaR warns you at
  **Continue** when the folder and label are longer than 60 characters and Windows long paths are switched off
  (section 4.1). [CHECK: kit-374]
- **Logs:** Help, *Open the logs folder*. One `shell-<time>.log` and one `r-<time>.log` per start
  (Linux `~/.config/MultiScholaR/logs`, Windows `%APPDATA%\MultiScholaR\logs`).
- **Working files of a session:** `~/.local/state/multischolar/run/<time>` (Linux) or
  `%LOCALAPPDATA%\MultiScholaR\run\<time>` (Windows); the last five are kept.

## 4. Importing your data

**DRAFT. The owner sets the final wording. Sentences marked [CHECK] are verified again at the build commit.**

The order is the same for every omic: start the project, import your results file, build or import the design, then
carry on with quality control. You import the data once. Each later step has its own button, and you only press the import button again if the
import stopped with a message: correct the cause, then press it again.

### 4.1 Start the project (all omics)

1. On the first page, click the tile of each analysis you want to run (Proteomics, Lipidomics, Metabolomics or
   Transcriptomics), then press **Start Analysis**.
2. In the window **Experiment Setup**, type an **Experiment Label** (a short name for this study, for example `study1`).
3. Look at **Directory Path**. This is the folder that will hold your project. To use another folder, press
   **Browse...**, or type or paste the full path into the box.
   - On Windows the box starts as `C:/Users/<your name>/MultiScholaR`. MultiScholaR creates it if it is not there yet.
     Elsewhere it starts as your home folder. [CHECK: kit-374]
   - In the desktop app, **Browse...** opens your computer's own folder window and puts the folder you choose into the
     box. [CHECK: kit-382]
   - You do not need to create a folder: MultiScholaR makes a new folder named with your experiment label inside the
     folder you choose. [CHECK: kit-381]
4. On Windows, keep the full path short. If the folder and label together are longer than 60 characters and Windows
   long paths are switched off, a warning appears when you press **Continue**. Shorten the folder or the label, or press
   **Continue** again to go on with this folder. [CHECK: kit-374]
5. Press **Continue**. The analysis tabs open. Start with **Setup & Import**.

### 4.2 Choose a file with a button or by typing its path (all omics)

Every file or folder choice on the import screens and in **Import Existing Design** has a **Select ...** button and, below
it, a box labelled **Or type or paste the full path**. In the browser, the list of places that opens starts with your
home folder.

1. Either press the button and pick the file, or type or paste the full path into the box.
2. If you type the path, press Enter or click outside the box. The path is read then, not while you type.
3. On Windows you can paste the path that Explorer gives with **Copy as path**. The quotes are removed for you.
4. A path that is not complete, does not exist, is a folder where a file is needed (or the other way round), or is a file
   type the step does not take, is refused with a message, and nothing changes.

### 4.3 Proteomics

You need two files from the same search: the results table from your search program, and the FASTA file the search used.

1. Export the results table from your search program. **Auto-detect** recognises the format; if it picks the wrong one,
   change it under **Override detected format**. The formats are:
   - **DIA-NN**: the main report of the run (a `.parquet` or `.tsv` file with one row per precursor and run).
   - **Spectronaut DIA**: a report with protein quantities. Under **Quantity type** keep **PG.Quantity**. A report with
     **PEP.Quantity** (peptide-level) is refused in this build.
   - **FragPipe LFQ**: the protein table with the MaxLFQ intensity columns. **Use MaxLFQ intensities** is ticked by default.
   - **MaxQuant LFQ**: `proteinGroups.txt`. **Use LFQ intensities** and **Filter contaminants** are ticked by default.
   - **Proteome Discoverer TMT**: the proteins table (or the PSMs table) with the `Abundance:` columns.
2. Under **Step 1: Import Searched Data File**, press **Select proteomics search results file**, or type or paste its path
   (section 4.2).
3. For DIA-NN, choose the workflow under **DIA-NN workflow (choose before import)**. On Windows, DIA proteomics is not available in this
   build (section 7). Choose before you press **Process Imported Data**.
4. Under **Step 2: Import FASTA File**, press **Select FASTA file**, or type or paste its path. Use the FASTA file your
   search used. A FASTA file downloaded from UniProt (headers start with `sp|` or `tr|`) gives UniProt gene names and
   annotation. [CHECK: the line under the heading, kit-390]
5. Under **Step 3: Organism Information**, check the **Taxonomy ID** and **Organism Name**. The start values are 9606 and
   Homo sapiens (human). If every entry of your FASTA file carries the same organism number (`OX=`) and you have not typed in
   the boxes, the boxes are filled from the FASTA file when you press **Process Imported Data**.
   - The taxonomy ID is the NCBI number of the species, for example 9606 for human and 10090 for mouse. To find it by
     name, search NCBI Taxonomy at https://www.ncbi.nlm.nih.gov/taxonomy .
   - If your FASTA file holds several species, tick **Mixed species FASTA (analyze organism distribution)**. The boxes
     are then switched off, and a window **Select Primary Organism** opens after processing, where you choose one organism
     and press **Confirm Selection**. Only that organism is looked up in UniProt and tested for enrichment.
6. The optional mapping files and **Configuration file (optional)** can stay empty. Leave **Capture Test Checkpoints
   (Developer)** unticked. Leave **Sanitize Sample Names** ticked unless you need the names exactly as they are (it makes them lower case and replaces spaces and punctuation).
7. Press **Process Imported Data** once. Wait for the green message **Data imported successfully!**. After the import,
   the next step is the **Design Matrix** tab; each later step has its own button. Press the import button again only if
   the import stopped with a message; correct the cause first. [CHECK: the next-step sentence, kit-385]

### 4.4 Lipidomics

You need the peak table (one row per feature, one column per sample) exported from your program.

1. Under **Step 1: Select Vendor Format**, choose the program that made the file: **MS-DIAL**, **Progenesis QI**,
   **XCMS**, **Compound Discoverer**, **LipidSearch** or **Other/Custom**. The file is read in the format MultiScholaR
   detects; choose **Other/Custom** only to type the column names yourself.
2. Under **Step 2: Import Data Files**, type an **Assay Name** (the default `LCMS_Pos` is fine for one file) and press
   **Select File**, or type or paste the path (section 4.2). If you have a second file, for example the negative-mode
   run, fill the second **Assay Name (Optional)** and its file the same way.
3. Under **Step 3: Column Mapping**, check **Lipid ID Column** and **Annotation Column**. They are filled in for the known
   programs. For **Other/Custom**, type the exact column names from your file.
4. Leave **Exclude Vendor-Normalized Columns** and **Sanitize Sample Names** ticked unless you have a reason. When the file
   loads, **Internal Standard Pattern (advanced)** is filled with a suggested pattern. Keep it unless you know that your
   internal standards are named differently; clear it only if you have no internal standards. Under
   **Negative intensities**, the default sets a negative value to missing and lists the features; the other choice stops
   the import so you can correct the file.
5. Check **Detected Sample Columns** and **Step 4: Validation**. A failed validation lists what to correct.
6. Press **Process Imported Data** once. The next step is the **Design Matrix** tab. [CHECK: kit-385]

### 4.5 Metabolomics

Follow section 4.4 step by step, with these differences.

1. The formats are **MS-DIAL**, **Progenesis QI**, **XCMS**, **Compound Discoverer** and **Other/Custom** (there is no
   LipidSearch).
2. The column to check is **Metabolite ID Column**, then **Annotation Column**.
3. There is no **Exclude Vendor-Normalized Columns** tick box. **Sanitize Sample Names**, **Internal Standard Pattern
   (advanced)** and **Negative intensities** are as in lipidomics.

### 4.6 Transcriptomics

You need one count table: a column with the gene ID, a column with the gene name, and one column per sample holding
whole-number counts.

1. The only format is **Count table (gene ID, gene name, sample counts)**. Sample column names must be the same as the
   sample names in your design.
2. Under **Step 2: Import Data Files**, press **Select File**, or type or paste the path (section 4.2). Leave the
   **Assay Name** as `counts`.
3. Under **Step 3: Column Mapping**, check **Gene ID Column** and **Gene Name Column**.
4. Check **Step 4: Validation**. A missing, negative or fractional count is refused, and nothing is rounded.
5. Press **Process Imported Data** once. The next step is the **Design Matrix** tab. [CHECK: kit-385]

### 4.7 The design: which sample is in which group (all omics)

The design tells MultiScholaR which sample belongs to which group. You need at least two groups. Open the **Design
Matrix** tab. There are two ways.

**A. Build it in the app.** In the builder, use these tabs in turn: **Factors** (add a name for each group), **Assign Metadata** (select the samples, choose the group, press **Assign**),
**Contrasts** (choose Group 1 and Group 2, press **Add Contrast**), then press **Save Design**.

**B. Import a design file you wrote.**

1. Make a folder that holds a tab-separated text file named `design_matrix.tab` (a different `design*.tab` name also
   works; the app then asks which file). Only a file whose name starts with `design` and ends in `.tab` is found, so a
   `.txt` name is not. In Excel, use Save As, choose "Text (Tab delimited)", then rename the file from `.txt` to `.tab`. On Windows, switch on View, File name extensions
   in Explorer before renaming, or the file becomes `design_matrix.tab.txt` and is not found; in Excel you can also type
   the name in quotes, `"design_matrix.tab"`. The columns are:
   - `Run`: the sample name, once per sample. Write it as it appears in your data. A name changed by **Sanitize Sample
     Names** is also accepted.
   - `group`: the group of that sample. Nothing may be blank.
   - `replicates`: the replicate number of the sample inside its group. Give each biological replicate its own number.
     Two samples of one group with the same number are read as technical replicates of one sample.

   An example with two groups and five samples (the columns are separated by a tab):

   ```
   Run	group	replicates
   sample_1	control	1
   sample_2	control	2
   sample_3	control	3
   sample_4	treated	1
   sample_5	treated	2
   ```

   A file `contrast_strings.tab` in the same folder is optional; without it, add the comparisons in the builder's **Contrasts** tab and press **Save Design**
   [CHECK: kit-368; see section 7]. It is a plain
   text file with no header and one comparison per line, written as `group<first group>-group<second group>`. For the
   example, to compare treated with control, the one line is (use group names made of letters, digits and `_`):

   ```
   grouptreated-groupcontrol
   ```
2. Make sure the data are already imported (section 4.3 to 4.6). The design is applied to the data you imported.
3. On the **Design Matrix** tab press **Import Existing Design**.
4. In the window **Import Existing Design Matrix**, press **Select Folder**, or type or paste the folder path in the box
   **Or type or paste the full path**, and choose the folder from step 1.
5. Proteomics only: the FASTA file and organism boxes in this window are used only for a folder that MultiScholaR saved
   earlier. For a design file alone, the FASTA file and organism of your import are kept.
6. Press **Import**. If the file does not match your data, a message lists the samples that are in one and not in the
   other, and nothing is changed.
7. Check the saved design on the tab (the table headed **Current Design Matrix**, under **Saved Results Preview**).
   It lists your samples with the groups from your file, and it is the design the analysis uses. If the builder above it
   still shows an earlier design, do not press **Save Design**. [CHECK: kit-368]

### 4.8 What comes next

After the design, the tabs run in this order: **Quality Control**, **Normalization**, then the differential analysis
(**Differential Expression** for proteomics and transcriptomics, **Differential Analysis** for lipidomics and
metabolomics). Proteomics has an **Enrichment Analysis** tab after that. Each tab has its own buttons; work from left
to right.

## 5. The STRING key, KEGG and Reactome

- STRING needs a personal key (free from string-db.org). In the application, type it into **Integration, Enrichment,
  Your STRING key**. It is used for that one query, the field is emptied straight after, and it is never saved in the
  project, the record or the logs. Type it again for the next query.
- If you run the integration from R with the package's `integration*` functions instead of the application, set the
  environment variable `STRING_API_KEY` before you start R and pass it as
  `integrationEnrichFactor(..., api_key = Sys.getenv("STRING_API_KEY"))`; never write the key in a script. It is not
  saved either.
- STRING, KEGG and Reactome are online services: enrichment needs an internet connection. The rest of the application
  works offline.

## 6. When something goes wrong: what to send

Send: what you did (omic, tab, button, the settings you chose), what you expected and what happened, the exact message
on screen (a screenshot is best), the version (Help, *About MultiScholaR*), your operating system, and the two log files
of that start (Help, *Open the logs folder*; the newest `shell-` and `r-` files). If a step stopped, also the
`*.log` files from that session's working-files folder (section 3).

Do **not** send: your data files, result tables, reports, saved sessions (`.tar`, `.rds`, `.qs2`), or the project
folder. Never send your STRING key. Logs can contain file and sample names: look through them first and replace
anything you cannot share.

## 7. Known limits of this build

- The RUV design panel is **pre-release**: its wording and defaults may still change. The screen no longer shows
  simulated performance figures beside the RUV choices; each choice has a short note on when to use it.
- **Design import and the builder:** if the design builder still shows the design from before an **Import Existing
  Design**, do not press **Save Design**: it would replace the imported design. Put your comparisons in
  `contrast_strings.tab` instead. [CHECK: kit-368; drop this line if it landed]
- **DIA proteomics** (DIA, DIA with limpa, and enrichment after a DIA analysis) runs on **Linux only**; on Windows these
  routes stop with a message.
- **Linux, DIA with limpa:** the fast engine is built for the processor of the build machine and can stop with
  "illegal instruction" on older processors. If that happens, choose the `limpa` engine instead and tell us.
- **Windows:** long project paths (section 3); the installer is unsigned (section 1).
- **Linux:** needs glibc 2.35 or newer and `/usr/bin/which`; RHEL, Rocky and Alma 9 and older, Ubuntu 20.04 and Debian
  11 are not supported.
- **Lipidomics and metabolomics:** cyclic loess normalisation is unstable on data with only two or three features;
  with four or more it behaves normally.
- No automatic updates: install each new test build as it comes.
