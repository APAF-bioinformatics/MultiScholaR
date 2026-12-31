# MultiScholaR NEWS

## MultiScholaR (unreleased; becomes 0.9.3)
* DRAFT WORDING FOR THE OWNER. Long group names are readable: a heat map title that would be cut off is wrapped, on screen and in the files of "Save Heatmap"; an RNA normalisation figure title that would be cut off (for example "after TMM (no unwanted variation removed)") goes onto a second line, as do cut volcano titles, the RNA "Significance Summary" chart title and the titles in the heat map files that lipidomics and metabolomics write themselves; the heat map title on screen is wrapped so that it stays whole when a window 1024 pixels wide or wider is resized, without drawing a large map again; a long name wraps inside its comparison list; and the three normalisation figures move onto a second row on narrow screens instead of shrinking. No value changes.
* DRAFT WORDING FOR THE OWNER. Summary and report (proteomics): a session file now holds the files of the RUV covariates step and the record of which table the correlation filter's figure belongs to, so a session loaded into an empty project gives Copy the same figure; where there is no record, Copy says where a figure of that name is and asks you to check it. Before a differential analysis, Copy no longer writes a results workbook holding only its headings. A covariates run without a search table no longer keeps the table of an earlier run.
* DRAFT WORDING FOR THE OWNER. Proteomics, Normalisation: the run is available as soon as Quality control has a protein table; the Quality control steps not applied are named on the page instead of being required.
* DRAFT WORDING FOR THE OWNER. A run of the normalisation that fails, the first one included: the page says "The last run did not finish." with the reason, or "Run it again." where no reason is recorded, and not "Not run yet", or "Normalisation done" (RNA) where the earlier result has gone.
* DRAFT WORDING FOR THE OWNER. Transcriptomics now has the heat map on the Differential expression page and the sample-correlation tab on the Normalisation page, as the other omics. Both draw log2 counts per million (the heat map the values of ruv_normalised_log_values.tsv, or of normalised_log_values.tsv when no RUV was applied); no result changes and no sample is removed.
* DRAFT WORDING FOR THE OWNER. Normalisation page: where the RUV step ran and its number of factors was 0, the "Normalisation done" card says that no factor was found and nothing was removed; after a run with a RUV step the card names the normalisation method again.
* DRAFT WORDING FOR THE OWNER. Proteomics, Normalisation: study_parameters.txt says "Protein Replicate Filter: not applied in this analysis" where that step was left out, and prints no settings for it. A table with the same protein ID on two rows gets a message that points to Duplicate Removal. "Run" is off while a step is running.
* DRAFT WORDING FOR THE OWNER. A batch, plate or plex entered for some samples only (from an imported design): the Normalisation page says why the options with batch are missing and the Differential analysis page that batch is not in the model, both naming the samples; the Design page heads such a design "Design in use", not "Design saved".
* DRAFT WORDING FOR THE OWNER. Metabolites and proteins: when a sample has no value in a column of the model formula (for example no batch), "Run differential abundance" is off and says which sample and column, as for lipids; before, the page read "Ready" and the press was refused.
* DRAFT WORDING FOR THE OWNER. Every omic: when an imported design folder's files cannot be written into the project (for example, the folder is read-only), the page now says so until a later save writes them, for as long as the window stays open (a project closed and opened again does not remember it). Meanwhile the Design step stays open, a report that would have to read those files is refused until you press Save on the Design page, a session file exported meanwhile says so when it is opened and its design files are the earlier ones, and the analysis record no longer names the earlier design file. Before, lipids, metabolites and RNA could say "Design imported successfully" and the report then read the earlier files.
* DRAFT WORDING FOR THE OWNER. Normalising again after the correlation filter: the page no longer says the filter is done; it asks for it again.
* DRAFT WORDING FOR THE OWNER. Lipids and metabolites, a session loaded from an .rds file saved by an earlier version (only these cannot be normalised again): "Run Normalisation Pipeline", "Apply Correlation Filter" and "Skip" are off and say why, and the page says that no filter step can be done there (to filter or normalise again, import the data again); before, they could be pressed, refused, and the filter named a step that was refused too.
* DRAFT WORDING FOR THE OWNER. A step whose button is off no longer reads "Ready" or asks you to press it (for example Quality control of a loaded, normalised session): it reads "Not ready", and the sentence beside it gives the reason and what to do.
* DRAFT WORDING FOR THE OWNER. Reopened project: the note "Your earlier steps do not open by themselves ..." goes away once a saved session has been loaded or new data imported; it stayed, and following it loaded the earlier session over the new work.
* DRAFT WORDING FOR THE OWNER. Reopened project without an exported session: after the import the Design page keeps the advice to copy the project folder and to check the formula, until the design is saved.
* DRAFT WORDING FOR THE OWNER. Copy to Publication Directory: before a differential analysis has been run the copy holds no contrasts_tbl.tab, because the comparisons on Design have not been tested.
* DRAFT WORDING FOR THE OWNER. Under "With RUV factors in the model" the page says what the figures draw: corrected for display only (RNA), adjusted for quality control only (DIA with limpa).
* DRAFT WORDING FOR THE OWNER. The heat map distance list no longer offers "Binary" (it reads each value as zero or not); Canberra stays. No saved session records this choice.
* DRAFT WORDING FOR THE OWNER. Normalisation page: the heading over the third stage of the quality figures follows the run: "RUV step" before a run, "No RUV applied", "With RUV factors in the model" (DIA with limpa covariates, RNA) or "RUV-Corrected".
* A button that was off while a step ran no longer stays off on a tab you left during the step.
* DRAFT WORDING FOR THE OWNER. Import, proteomics: the page says what each DIA route does (classic removes and averages; DIA with limpa models why values are missing); the route is called 'DIA with limpa (models missing values)', and the filling of missing peptide values is called 'imputation from technical replicates' everywhere. No calculation changed.
* DRAFT WORDING FOR THE OWNER. Enrichment: the significance cutoff starts from the cutoff of the differential analysis and says "Taken from the differential analysis"; a value you type stays, and a loaded run keeps its own.
* DRAFT WORDING FOR THE OWNER. Enrichment: where protein names were looked up for all species and no organism is entered, the page says so under the organism box.
* DRAFT WORDING FOR THE OWNER. Design page, all omics: 'Add every pair' and 'Compare every group with this one' add the comparisons in one press.
* DRAFT WORDING FOR THE OWNER. Design page, all omics: pairs (the same patient before and after) are not modelled; the page says so, and what entering the pair as batch costs.
* DRAFT WORDING FOR THE OWNER. Proteomics: the step list, the next-step line and the Design page ask for a comparison, as for lipidomics, metabolomics and transcriptomics; the Design page no longer says that every pair of groups is compared without one. Results made so before stay done.
* DRAFT WORDING FOR THE OWNER. Differential abundance / expression: the result card calls the threshold by the box's name, 'FDR threshold' (it said 'q-value threshold'). No calculation changed.
* DRAFT WORDING FOR THE OWNER. Problems are reported on the repository's issue page: messages that asked to keep or send log files now give its address, name the two files, and say that logs can hold sample names and file paths and that the page is public. Installed application: a new Help > Report a problem.
* At first start the theme (light or dark) follows the computer's setting; before, it was always dark. A theme chosen with the switch is kept, also in the installed application. An earlier version stored "dark" by itself, so where one was used before, the page stays dark until the switch is used.
* DRAFT WORDING FOR THE OWNER. LFQ import: a file whose rows are all removed by the ticked boxes is refused with a message instead of giving an empty table. Quality control: the sample filter's refusal names its box; the peptide Replicate Filter on the column "group" no longer asks for replicate numbers; two notes about one-condition peptides and "0 removed" are hidden while the column is "replicates".
* DRAFT WORDING FOR THE OWNER. LFQ import: two new tick boxes, both off unless you tick them: MaxQuant "Only identified by site" rows and FragPipe contaminant rows ("Protein" name starting with "contam_"). Off, the imported table is as before. On, the import summary, the analysis record and the report give the number of rows removed.
* DRAFT WORDING FOR THE OWNER. DIA: the peptide Replicate Filter now groups runs by condition (column "group") instead of by replicate number. Default DIA results can change slightly (public p15 set: 903 to 902 unchanged proteins called of 20,988). Projects that hold "replicates" keep it, and "replicates" can still be chosen. With replicate numbers that run on over the conditions, the old start value removed every peptide.
* DRAFT WORDING FOR THE OWNER. DIA: "Min Peptides per Sample" now takes any whole number from 1 (it still starts at 500). LFQ and TMT: when no protein ID occurs twice, Duplicate Removal is recorded without a press. The normalisation page says whether LFQ or TMT values are already normalised. Protein Evidence, RNA counts that are not whole numbers, and a missing DPC engine have clearer sentences.
* DRAFT WORDING FOR THE OWNER. Integration, Record: one button, "Save the results and write the report". If the results cannot be saved no report is written; if the report fails the saved results stay. The page says which part failed, and whether an earlier report is still in the folder. With a trained model the Record step reads "Ready" rather than "Not ready yet". "Save tables and figures to the project" on Results is unchanged.
* DRAFT WORDING FOR THE OWNER. Integration: where a setting or an enrichment test quotes simulation results, one sentence stays in view (in the enrichment tests, one with the highest false-call rate) and the rest is under "Details and simulation results"; the Model page says "the standard values are filled in" once; the convergence setting says that Slow is the most exact and Fast is for a first look.
* DRAFT WORDING FOR THE OWNER. After a normalisation, filter or RUV step is applied again, the earlier differential results read "Out of date" in the step list, on the result card, in the next line and in the message after loading a saved session, with the reason and what to press.
* DRAFT WORDING FOR THE OWNER. Integration: after a new training the Record page says when the earlier record and report were saved and that they were made before it; the summary table of the factors scrolls sideways on a narrow screen.
* DRAFT WORDING FOR THE OWNER. Proteomics enrichment: the line about a saved comparison that was not analysed yet now names the button and page as they are called ("Run differential abundance", "Differential abundance").
* DRAFT WORDING FOR THE OWNER. A differential analysis whose results could not be saved on disk is no longer shown as done on its page: the page says the results are not saved and what to do next.
* DRAFT WORDING FOR THE OWNER. Proteomics: the message after Load Filtered Session names the same next step as the step list, also when a RUV-III computation had failed.
* In a narrow window, a warning about an unwanted factor beside the Run button no longer covers the settings: the button bar scrolls away with the page.
* DRAFT WORDING FOR THE OWNER. Differential abundance / expression: the warning that an estimated unwanted factor is associated with your groups is now beside the Run button, so it is seen before the run is started. Its wording and when it appears are unchanged.
* DRAFT WORDING FOR THE OWNER. Integration: the pages have the new layout (the next step at the top, one bar of buttons, the result in a card, each setting of the results beside the figure it changes); after a new sample table or model the later pages read "Out of date". No calculation changed.
* DRAFT WORDING FOR THE OWNER. Integration, Results: a number box holding a value that cannot be used (0, -1, empty) now says so at the box and the last results stay; before, all the results were replaced by a refusal.
* DRAFT WORDING FOR THE OWNER. Integration: Import shows progress while it runs; Record shows a methods text of about 150 to 250 words with the full text under "Full technical details" (the saved files are as before); Model says what a training run does; settings have a line of help.
* DRAFT WORDING FOR THE OWNER. Integration, after checking the new pages: an omic saved again after the import can be imported again (the Import button no longer stays off); the methods text no longer says that factors were tested against the groups when none was; while a model trains the page says so; after a change of the training settings or a failed training the step list and the next line say what is left to do.
* DRAFT WORDING FOR THE OWNER. The circles above the pages are gone: each tab now carries its step number and a word ("Done", "Do this now", "Not ready yet", "Optional", "Out of date"), and a line above says what to do next. On Differential abundance / expression the buttons sit in a bar that stays in view, a button that cannot be used says why, and the result is summarised in a card with the status text under "Details".
* DRAFT WORDING FOR THE OWNER. One name for the testing step everywhere you read it: "Differential abundance" for proteins, lipids and metabolites, "Differential expression" for RNA (tabs, buttons, messages, figure titles, reports). Spelling is British ("Normalisation", "Finalise QC", "Colour"). Headings the application reads back from study_parameters.txt are unchanged.
* Proteomics enrichment: new button "Download all comparisons (.zip)", one folder for each comparison.
* Integration, Record: new buttons "Download the report" and "Copy the methods text".
* Integration, Model: while a model trains on the worker, Train is off and there is a button "Cancel training".
* Integration: the Save buttons on Results and Record are off until the save has finished.
* Proteomics: after a new differential analysis, study_parameters.txt no longer lists the enrichment settings of the run made on the earlier analysis.
* Proteomics: enrichment now runs for a design saved without comparisons, on the comparisons the differential analysis tested; before, it stopped with an internal message naming missing tables.
* DRAFT WORDING FOR THE OWNER. Proteomics: differential abundance results brought back by Load Filtered Session count as done: Summary and report opens and no new run is asked for. Results that do not belong to the loaded table are not shown, as before.
* DRAFT WORDING FOR THE OWNER. While a differential analysis runs, the page says "Running", and a screen reader is told once. After a refused run, earlier results that still hold stay "Done" and the refusal is a sentence of its own.
* DRAFT WORDING FOR THE OWNER. Changing only the comparisons on Design no longer sends the step list back to the differential analysis: the step stays "Done". The Design page says the comparisons have changed, and the result card says the results are of the comparisons tested then; running again uses the new ones.
* At high zoom or in a narrow window, messages no longer cover the list of steps. The empty "More" part on Quality control is gone, and the lipid and metabolite pages say to import data first.
* DRAFT WORDING FOR THE OWNER. A report made before the app was restarted or a session loaded is no longer shown as done; the page says it is from an earlier session.
* Dark theme: the Copy, CSV and Excel buttons and page numbers of tables can be read again, and a wide table can be scrolled with the keyboard.
* DRAFT WORDING FOR THE OWNER. Interactive volcano: the 'Save Data' and 'Save Plot' menus are no longer cut off at the edge of the plot in a small window.
* DRAFT WORDING FOR THE OWNER. Keyboard: a link 'Skip the interactive plot' before the interactive volcano (seen when it has the focus) opens the results table.
* DRAFT WORDING FOR THE OWNER. Differential abundance / expression: each number box (FDR threshold, fold change, Top N, Max Rows) says its usual range underneath. A value the analysis or its table cannot use (for example an empty fold-change box) is named there, and the run button is off with the same sentence, instead of an error after the press.
* DRAFT WORDING FOR THE OWNER. The report, the copy and the Summary step now read "Out of date" when what they were made from is no longer the present result (a new differential run, normalisation, filter, Undo, Reset, design change or loaded session, or a new enrichment run). An enrichment result that is out of date no longer holds back the Summary page.
* DRAFT WORDING FOR THE OWNER. Messages now name the tabs as they are called (Import, Design, Quality control, Normalisation), also in the desktop application's "stopped" boxes.
* DRAFT WORDING FOR THE OWNER. Proteomics (LFQ, TMT): the Duplicate Removal card names the aggregation method the step recorded, also when the step ran by itself or a saved session was opened.
* DRAFT WORDING FOR THE OWNER. Proteomics (LFQ, TMT, DIA), Duplicate Removal with "max" (also "min" or "sum" from a script): a protein with no value in a sample now stays missing. Before, "max" gave -Inf there ("min" Inf, "sum" 0), which the Protein Replicate Filter counted as measured, so proteins with too few values were kept and tested and the results of other proteins shifted. Affected: analyses that used "max", "min" or "sum", in all versions before this one, including 0.9.0 to 0.9.2; "mean" (the default) and "median" are not affected. Saved results are not changed. Where the step's method is recorded, the step's card and the report say it; to correct it, press Undo until Duplicate Removal itself is undone, then run it and every later step again.
* DRAFT WORDING FOR THE OWNER. RNA: a project whose pooled or QC samples have a group of their own (for example Pool) can run the differential expression again. Before, it stopped with "empty group(s)", with and without RUV. The pooled and QC samples are left out of the model, and their group with them; other results do not change.
* DRAFT WORDING FOR THE OWNER. Proteomics, DIA with iq MaxLFQ: study_parameters.txt says whether missing peptide values were imputed from technical replicates, the imputation was skipped, it filled nothing, it ran without a recorded count, or this is not recorded; before, it always said they were imputed. The report's imputation sentence says the same. No calculation changed.
* DRAFT WORDING FOR THE OWNER. Copy to Publication Directory: when the earlier results folder cannot be backed up (a file open or unreadable in it, or the backup folder cannot be made), nothing is copied and the earlier results stay as they were; before, the new files were written over the earlier ones without a full backup. When the backup works but the earlier folder cannot all be moved, nothing new is copied and the earlier files are put back; if they cannot be, the message names the complete backup.
* DRAFT WORDING FOR THE OWNER. Every figure by group, in all omics, now uses one set of colours, on screen, in saved files and in the reports, and a group keeps its colour when all samples of another group are removed. Up to eight groups the colours stay apart for the common kinds of colour blindness; with more groups use the group names and shapes. A project or session saved by an earlier version records no full group list: its figures colour groups as before (a group's colour can move when another group loses all its samples) until the design is saved again. Only the colours change.
* DRAFT WORDING FOR THE OWNER. Differential heat maps in the app: the legends are stacked in one column, so their titles no longer run into each other, and long group names are no longer cut.
* DRAFT WORDING FOR THE OWNER. RNA figures of the RUVs values say "Values shown: corrected for display only"; a figure that could not be drawn is named by "RUV step", not "RUV-corrected"; Copy labels an earlier project's RNA table by what its record says; DIA PCA figures say how many features they used.
* DRAFT WORDING FOR THE OWNER. Differential analysis and reports: one shorter sentence on the residual degrees of freedom for all omics (only the terms that are not 0, one line when all assays agree); lipid and metabolite pages and reports say that p-values are adjusted within each assay.
* DRAFT WORDING FOR THE OWNER. PCA figures of a table with fewer than 200 features use all of them (before: the most variable 10 %); the caption says how many were used. Figures and stored PCA results of such tables differ from earlier versions.
* DRAFT WORDING FOR THE OWNER. Where the RUV step applied no factor, the combined figure says "No RUV applied" instead of "RUV-Corrected", and the RNA display table is written as normalised_log_values.tsv ("TMM logCPM, no RUV applied"); Copy still finds the earlier name.
* DRAFT WORDING FOR THE OWNER. Quality control counts: with the background worker (the installed application), each protein-level step replaced the counts of the steps before it, so the figure showed one bar; they are now kept, and a large table (several thousand proteins) no longer stops a peptide step with "unsupported completion context". A later figure no longer shows counts of an undone step (also after Undo and straight to Normalisation), of a new import's earlier file or of a session open before, and a step applied again after Undo shows its own peptide total. No result table changes.
* DRAFT WORDING FOR THE OWNER. Design import: a `contrast_strings.tab` written by an older version (lines such as `KO_vs_WT=groupKO-groupWT`, sometimes under a first line `contrasts`) is now read: the comparison after `=` is used and the app gives it its own name; where the file's name differs, a message that stays says both names and the direction. Before, the differential analysis did not finish (proteomics, metabolomics, transcriptomics) or ran under a garbled name such as `WT_vs_KO=groupKO_vs_WT` (lipidomics). A line whose comparison cannot be read is refused and quoted.

* DRAFT WORDING FOR THE OWNER. A comparison with a name that could mean two things (a group called like the model's name for another group, such as A beside groupA, or like a column of the design, such as age) is no longer tested as one of them: it is refused, saying which name to change (all omics).
* DRAFT WORDING FOR THE OWNER. Saving the formula `~ group + 0` or `~ group - 1` on the Design page now writes the same comparisons as `~ 0 + group`, so the differential analysis runs. A comparison saved for another formula is refused naming the comparison, the formula and what to do (all omics).
* Groups whose names start with a digit (`1h`, `24h`): the results, the table and figure of the number of significant molecules and their copies carry your own names (`24h_vs_1h`), not the internal `grp_24h_vs_grp_1h`. In the long results table the columns with each sample's values were empty (`log2norm.1.left`); they now hold the values and are headed by sample and group (`log2norm.S4.24h`). Test results are unchanged. A comparison whose first group is a decimal (`0.5`, `1.5h`) now runs, a group called `grp_1` beside `1` keeps its name and its own low-intensity mark, and a group whose name contains `group` keeps it in the long table.
* DRAFT WORDING FOR THE OWNER. Lipidomics, metabolomics and transcriptomics import: an Excel workbook (.xlsx) can be chosen; the first visible sheet with data is read, the page names it when there are several and says how many hidden rows were read. Parquet and old or password-protected Excel files are refused with a sentence, as are dates among gene names or numbers, formulas with no stored value, a title above the column names and a sheet of one column. The page names .xlsx among the files it reads, and the file window no longer offers .parquet.
* DRAFT WORDING FOR THE OWNER. Proteomics: the organism boxes of the import pages and of Enrichment start empty (human is no longer filled in). With the box empty, Save Design looks protein names up for all species, and enrichment then uses only the entries of the organism you enter, with the results of entering the number first. Ensembl protein IDs need the number and a second save.
* DRAFT WORDING FOR THE OWNER. Proteomics: with the organism box left empty, the differential analysis result files have two more columns, the organism number and the lineage that UniProt gives for each protein.
* DRAFT WORDING FOR THE OWNER. Proteomics enrichment: a strain or subspecies number of one of g:Profiler's species (for example 559292, UniProt's reference yeast) is analysed under the species number (4932), and both numbers are written with the results. Before, KEGG and Reactome were not tested for it.
* Copy to Publication Directory no longer takes an enrichment table that a later run, not held by the loaded session, wrote under the same name; the table is named as not copied and the report lists no term.
* DRAFT WORDING FOR THE OWNER. Proteomics report: the enrichment method, correction and cutoffs come from the analysis record; a method that is not recorded is no longer described as clusterProfiler with Benjamini-Hochberg. After a session load that left the enrichment files out of the project, Copy and the report say so and the Enrichment step is not marked done.
* DRAFT WORDING FOR THE OWNER. Proteomics Quality control: the steps are numbered and marked ("Done", "Do this now", "Not done", "Skipped", "Needed to finish"), each step's buttons sit in a bar that stays in view, the result card says what the step removed and with which settings, and long texts are under "Details". The replicate, grouping and exclusion columns are chosen from a list.
* Proteomics: the number of proteins for differential analysis in study_parameters.txt is now the number tested, or to be tested. With RUV factors in the model this can be more than the number left in the RUV-corrected table, and the sentence on RUV in the DIA, LFQ and TMT reports now gives the number tested. Before, both numbers in study_parameters.txt could also be left over from before a Reset or an Undo, or state a RUV correction that the last run skipped. The number of the organism filter is listed only for the enrichment of the current data. After a skipped correlation filter the export summaries (proteomics, lipidomics, metabolomics) say the filter was skipped instead of giving a threshold.

* DRAFT WORDING FOR THE OWNER. Differential analysis with group names that start with a digit: comparisons are no longer refused ("object 'groupgrp_...' not found") when one group name is part of another, such as 1h and 11h, or 1, 2 and 10.* Proteomics: the number of proteins for differential analysis in study_parameters.txt is now the number tested, or to be tested. With RUV factors in the model this can be more than the number left in the RUV-corrected table, and the sentence on RUV in the DIA, LFQ and TMT reports now gives the number tested. Before, both numbers in study_parameters.txt could also be left over from before a Reset or an Undo, or state a RUV correction that the last run skipped. The number of the organism filter is listed only for the enrichment of the current data. After a skipped correlation filter the export summaries (proteomics, lipidomics, metabolomics) say the filter was skipped instead of giving a threshold.
* Import into a project with a saved design: the message says that the saved project keeps the earlier design and tables until the design is saved, and the saved project's copy of the imported file and its import summary are replaced only then.
* Design-folder import: when config.ini or the earlier comparisons file of the project cannot be written or removed, this is said instead of success.
* Loading a session no longer keeps what the analysis open before had and the session does not record: the organism and taxon (also in study_parameters.txt); for proteomics also the protein annotation, sequences, column mapping and RUV control list, and the differential analysis and enrichment settings and organism filter of steps the loaded analysis has not run; for a lipidomics or metabolomics session saved by an earlier version, its configuration, quality control settings, counts and those step settings. A proteomics `.rds` session saved from now on records the organism, column mapping and RUV control list. A session without protein annotation, in a project that has none, says so (draft wording).
* The model formula is now written to config.ini by replacing the file whole: on a full disk, in a read-only folder or with the file open elsewhere the earlier config.ini stays, and after an analysis or a load a message says so (draft wording).
* Installed application on Windows: one cause of the analysis engine stopping by itself is removed (a fault in R 4.6.1 when its output goes to a pipe; the engine now writes straight into its log file). Background work without a STRING key is started so that the same fault should not end it; a STRING run with a key can still, rarely, say that it stopped unexpectedly.
* DRAFT WORDING FOR THE OWNER. An analysis page whose server cannot start now says so on the page, with the reason and where the log is; before, its buttons did nothing and only the log said why.
* DRAFT WORDING FOR THE OWNER. Experiment Setup no longer warns above 60 characters on Windows: it compares the paths the app will write (the quality-control figures and temporary copies included) with what the computer takes, refuses a folder in which nothing could be saved, warns where some results may not fit, and says so again when a design with long group names is saved.
* DRAFT WORDING FOR THE OWNER. Differential analysis results that cannot be written are now said in a message that stays and names the files; no "analysis complete" is shown, the step is not marked done (on proteins the page says whether the results shown are from the earlier analysis), and where the folder path is too long no notice advises pressing the button or running the analysis again: Copy, the report and Save Workflow Arguments give that reason instead of asking to run the analysis again.
* DRAFT WORDING FOR THE OWNER. Windows with long paths off: the longest of the app's working paths inside a project is about 30 characters shorter (more with long group names), so projects in deeper folders keep their results. Pending files are put down to the folder only when the last attempt failed for the path length; where only quality-control figures or the saved session may not fit, Save Design says the folder "may be" too long.
* DRAFT WORDING FOR THE OWNER. Proteomics Copy: in a project made with an earlier version, when the correlation filter figure is left out the page says why and where a file of that name is, instead of advising to filter again.
* DRAFT WORDING FOR THE OWNER. Summary and differential abundance pages: a refused report no longer asks for 'Copy to Publication Directory' twice in one message, and the differential abundance page says when every comparison was removed after the run.
* DRAFT WORDING FOR THE OWNER. Summary, all omics: when the report file is open in another program (for example Word) or cannot be written, Generate Report says so before it starts, names the file and leaves the earlier report as it was; other failures give the error. The message stays until closed, the session summary no longer shows the earlier report as the result of that press, and the template line is updated once the template has been added.
* DRAFT WORDING FOR THE OWNER. Loading a saved session now takes down the notice that the project holds the data of another, imported folder.
  Before, the notice stayed although it was no longer true.

* The sample-correlation filter names the samples it removed, with their groups and how many are left, and asks before it would remove every sample of a group. A comparison with a group that has no sample left says so when the differential analysis is run.
* DRAFT WORDING FOR THE OWNER. Normalisation page: how the number of RUV factors is chosen no longer goes back to the default when it was picked while the app was still busy; when the chosen rule is not offered for another RUV approach, the page says so.
* DRAFT WORDING FOR THE OWNER. Design page, every omic: samples, labels or a replicate number chosen while the app was still finishing an "Assign" (or a sample removal, a technical-replicate Assign, "Add group label" or "Set sample type") could be emptied again, and the next "Assign" then did nothing without a message. Such a choice now stays, and "Assign" without samples or without a label says that nothing was assigned.
* Proteomics differential abundance: with no saved session in the project, Load Filtered Session says so at once instead of first asking about replacing the open analysis.
* DRAFT WORDING FOR THE OWNER. Installed application: "MultiScholaR is not answering" no longer appears while the page waits for your answer or a print or file window is open, just after the computer wakes from sleep, or while a step is running; its text says what would be lost. A step or a silent engine puts it off only for a limited time (one hour with a step recorded as running, five minutes otherwise).
* Load Filtered Session (lipidomics, metabolomics, transcriptomics): after a project file, config.ini included, was changed since the session was saved, the load asks again instead of saying the analysis is already open.
* DRAFT WORDING FOR THE OWNER. Linux installer: when the files cannot be written (for example the disk fills up) it now says in one message that nothing was installed, and leaves nothing half-installed; an earlier installation of the same version stays as it was.
* DRAFT WORDING FOR THE OWNER. Installed application: the notice shown when the analysis steps cannot run separately now says in plain words what that means and what to do.
* DRAFT WORDING FOR THE OWNER. Installed application: Help > About gives the version, build date, licence, project folder, log folder, how the steps run and how to cite, then the technical details, with a Copy button; Help > How to cite gives the package's own citation.
* DRAFT WORDING FOR THE OWNER. Installed application: a new "Open results folder" action (File menu; a button for the header and the Summary page) opens the present project's folder. It takes the path from the analysis engine, never from the page, and is not shown outside the installed application.
* Lipidomics and metabolomics: after an analysis corrected with RUV-III is loaded from its .rds session (a session saved by an earlier version), the file for the integration holds the values before correction with the corrected values beside them and names the correction, as when the analysis was made; before, it held the corrected values as if they were uncorrected. Where such a session holds no values before the correction (the correction of earlier versions stored none), or does not record whether RUV-III was applied (version 0.9.0), no files for the integration are written and a message says so (draft wording); files from an earlier save are left as they are.
* Lipidomics, metabolomics and transcriptomics: importing data into a project with a saved design no longer replaces the data tables of that design; they are replaced when you save the design again.
* Lipidomics, metabolomics and transcriptomics: importing a saved design folder that fails part-way now leaves the session as it was before the import.
* Proteomics: after a session is loaded, study_parameters.txt no longer names the accession clean-up, RUV, FASTA or mixed-species settings of the analysis that was open before, where the session holds none. After an older `.rds` session, an RUV result file already in the project is still listed there.
- Proteomics Quality control and Normalisation: the figure of counts after each step can be read with a long history: its numbers and titles are no longer cut off or on top of one another, and with more than four steps the charts stand one below another and neighbouring steps have different point shapes. The counts are unchanged.
- Loading a proteomics .rds session reads the project's FASTA gene-name table and RUV control list again, and the annotation message no longer mentions FASTA gene names when there are none.
- A session that records no model formula, FDR threshold or fold-change cutoff of a differential analysis now says so on the differential analysis page, shows the defaults and names the limits of the project's earlier analysis record, if there is one; limits a session file does hold are put back. The choice of how significance is decided is put back where the file records it, and is otherwise Benjamini-Hochberg, with a line saying so.
- config.ini takes the model formula and the time it was saved in one write; a full disk can no longer cut off its last lines, and a left-over cfg.tmp is not sent to GitHub.
- Session archives record the differential analysis and enrichment settings, so study_parameters.txt still states the steps that were run after a load; for older archives it states what their own records hold.
- Co-regulation view: a comparison or factor picked while the view is taking in a model is no longer put back.
- Integration results: a factor or data set picked while the results are being worked out again is no longer put back.
- RNA: after "Undo last step" the Normalization page no longer shows the undone run's RUV plots and patterns (no number changes).
- DIA: every quality-control step that carries the identifications on (not only Precursor Rollup and Protein Evidence) now asks before going on without the Q-value filter, once per import (draft).
- DIA, LFQ and TMT: the Protein Replicate Filter result says how many proteins it removed and how many of them were measured in one group only (draft).
* Proteomics: after a correlation filter that failed, the next successful one is recorded with its own sample pairs only (they were listed twice).
* Proteomics DIA with limpa: a normalisation run without RUV left the RUV covariates files of the earlier run (design, adjusted matrix, factor-number table and its figure) in the protein_qc folder. A new normalisation now removes them.
* DRAFT WORDING FOR THE OWNER. Normalization page: "Apply Correlation Filter" and "Skip" pressed before the normalisation did nothing and said nothing (lipidomics, metabolomics), or answered in internal words (proteomics). Each now says to run the normalisation first and that nothing was changed. On an older saved session that is already normalised they give the way the normalisation itself would give (Undo, or import the data again).
* Proteomics DIA: a peptide checkpoint that could not be opened because the load could not be recorded no longer empties the summaries of the analysis that stays open.
* DRAFT WORDING FOR THE OWNER. Proteomics DIA: Protein Evidence, Precursor Rollup, Imputation or Log2 Matrix pressed after the protein rollup answered in internal words. Each now says that the step belongs before the rollup and how to go back.
* DRAFT WORDING FOR THE OWNER. Proteomics: with samples of only one group left, the differential analysis said to remove "group" from the formula. It now says that only one group has samples, names it, and says how to get a second one.
* DRAFT WORDING FOR THE OWNER. Normalization page, every omic: saving a changed design put the RUV grouping variable, "Color by" and "Shape by" back to "group" without a word. Each choice now stays while its column is in the design; where the column is gone, "group" is selected and a message says so.
* All omics: Load Filtered Session now asks first when it cannot check which project the saved data belongs to, and reads that check in folders with accented or Greek letters on Windows; transcriptomics now also asks before loading another project's saved data.
* All omics: in a project opened with "Use Existing Project" that already holds results, importing data now asks first and names the results folder; before, the import and the later steps replaced those files without a question. The question names the results folder; the later steps can also replace the project's settings and latest session files.
* Loading a session now says that unsaved Design page entries will be lost when you have added a group or factor label that no sample carries yet.
* Proteomics: the notice that a session was saved by an earlier version is no longer shown again when you export and load your own session in the same window.
* Load Filtered Session (lipidomics, metabolomics and transcriptomics): after the differential analysis has been run again with another significance threshold, fold-change cutoff or method, loading the exported session no longer answers that it is already open.
* Loading a session no longer says that unsaved Design page entries will be lost when the only difference from the saved design is a pooled, QC, blank or ungrouped sample that the save had recorded or left out.
* Proteomics: after a session is loaded, study_parameters.txt no longer names the accession clean-up, RUV, FASTA or mixed-species settings of the analysis that was open before, where the session holds none.
* DRAFT WORDING FOR THE OWNER. Proteomics reports with g:Profiler name the lists that were answered with no significant term and the lists not run because no protein passed the cut-offs; results made before this keep the earlier sentence.
* Lipidomics and metabolomics reports no longer print an empty "Pathway Enrichment Analysis" section; the application runs no pathway enrichment for them.
* DRAFT WORDING FOR THE OWNER. Session Summary, every omic: a repeated Copy to Publication Directory says "Copied again", with the number of files and the folder the earlier copy was moved to.
* DRAFT WORDING FOR THE OWNER. Lipidomics, metabolomics and transcriptomics: Copy to Publication Directory looks for the comparisons, the design matrix and the settings before it writes anything, and a refusal names what is missing; before, it moved the earlier copy and wrote files, then refused.
* DRAFT WORDING FOR THE OWNER. Lipidomics, metabolomics and transcriptomics: Copy to Publication Directory writes the comparisons the differential analysis tested into contrasts_tbl.tab, also when the Design page has been changed since, and no longer calls the copy incomplete for a project without comparisons.
* DRAFT WORDING FOR THE OWNER. Session Summary, every omic: Copy to Publication Directory and Generate Report ask first when the differential analysis has not been run, with "Go on without it" and "Cancel".
* DRAFT WORDING FOR THE OWNER. Session Summary, every omic: Save Workflow Arguments and Copy to Publication Directory with an empty experiment label now say under the field that the label is missing and that nothing was saved or copied; before, they said nothing.
* DIA with limpa, installed application: the Accession Cleanup record of a run is kept, so accession_cleanup_results.RDS is written and study_parameters.txt states whether full UniProt metadata were used; and Copy now includes the correlation filter's figure.
* study_parameters.txt no longer lists the enrichment settings of an earlier differential analysis when the current one has not been enriched.
* DRAFT WORDING FOR THE OWNER. Summary and analysis pages: after a Copy stopped by older results files, Generate Report opens the dialog that moves them; without a current analysis the refusal leads to that dialog; the analysis page says when the comparisons were changed after the run; a report without an enrichment table says that no enrichment run of the analysis is recorded.
* Differential abundance, after the comparisons are edited on the Design step: the volcano, heat map and table keep offering the comparisons that were tested, instead of showing 'contrast is absent or ambiguous'; the next run tests the new ones.
* DRAFT WORDING FOR THE OWNER. Proteomics, interactive volcano: 'Save All' saves the whole table without the browser's yes/no question, as lipids, metabolites and RNA already do. Left open, that question stopped the application, and the installed application then offered to restart it and lose the open analysis.
* DRAFT WORDING FOR THE OWNER. Export of the normalised data before it can be made (also in a project opened again), every omic: a line under the Export button says what to press first and stays until the export is possible; before, a notice showed for 5 seconds.
* DRAFT WORDING FOR THE OWNER. Internal texts replaced by sentences that say what happened and what to do: a search-results file that is not a table (also a PDF or Excel file under a text ending), a MaxQuant file without intensity columns, repeated peptide rows, a copy with required files missing, data that changed while differential results were written, and the note under Load session.
* DRAFT WORDING FOR THE OWNER. Proteomics: a cut, changed or wrong session file or peptide checkpoint is refused as not being a complete MultiScholaR file (it was blamed on the disk, or answered with internal text), and nothing of it stays in the project.
* DRAFT WORDING FOR THE OWNER. Save Heatmap, every omic: says "saved" only for files it wrote and names the full folder; a failed save names the files not written; without a heat map it says so (and a comparison without a heat map no longer saves the one drawn before). Lipidomics and metabolomics: Copy to Publication Directory includes the saved heat map, also one saved by an earlier version.
* Lipids and metabolites: "Import Existing Design" with a design file on its own no longer takes numeric annotation columns (such as m.z or retention time) for samples and refuses a correct design.
* An import button stays off after a file failed to arrive, and says to choose it again; before, a press could import the file chosen earlier.
* The notices about an unreadable FASTA file and about another folder's data are taken away when a later import makes them out of date.
* An import button is off while a chosen file is still uploading, with the reason under it, and comes on by itself when the file has arrived; before, a press at that moment was read before the file was there.
* After a loaded session, an option you choose while the next import is running, or change and put back to the loaded value, stays yours; before, the import could put it back to the page's default.
* Proteomics, "Import Existing Design": what was read and filled in is said in one message at the end; warnings and refusals stay separate.
* Design page: a script that sends no factor or an unknown technical-replicate numbering mode no longer ends the session.
* Refusals for runs without a replicate number name the runs and say what to enter; a word such as "Na" in that place is named.
* TMT import: a table with the same "Abundance" heading twice is refused as such, not as unreadable.
* Design import refusals now say "the design file" (not "design_matrix.tab") and that the design can also be entered on the Design page.
* A path box emptied after a choice now says which file or folder is still chosen.
* Setup window: Continue with an empty experiment label or folder now says so under that box. Design page: "Import Existing Design" pressed without a folder now says that no folder is chosen.
* Design page: "Import Existing Design" from a folder that is not the project's own now says that the project's data are now that folder's data, and names the folder.
* DRAFT WORDING FOR THE OWNER. Proteomics: a chosen FASTA file that cannot be read is now said on the page; the import goes on without gene names and annotation from it, as before.
* Transcriptomics: in a count table whose first column is X, No or n and only numbers the rows, the gene-ID column that follows (for example Geneid or ensembl_gene_id) is proposed as the gene ID; before, the row numbers were proposed.
* Proteomics: after a saved DIA with limpa session is loaded, the workflow choice on Setup & Import shows that workflow and new data can be imported; before, it still showed the iq workflow and the new data were refused.
* Integration, Record: after the results are saved again, or the factors are enriched again, the earlier report and methods text are no longer offered; save the record again.
* Proteomics enrichment: it runs on the comparisons the differential analysis tested, and names each comparison saved on Design that it leaves out, with the reason. Comparisons the model cannot test are left out and named; a comparison saved after the analysis no longer stops the run.
* Enrichment and co-regulation: the interactive figures have a name for screen readers, which says that the values are in the table below.
* Integration, Results: new "Summary of the factors" table at the top: for each factor the share of variation between the groups with its adjusted p-value, and the share of each data set explained.
* DRAFT WORDING FOR THE OWNER. Screen readers: the RUV and normalisation figures now say what is drawn, with numbers from the figure itself where it holds them (before, "Plot object" or "pca - proteins").
* DRAFT WORDING FOR THE OWNER. Heat map, enrichment and p-value histogram titles and the axes and panels of the "number significant" charts name comparisons the same way ("A compared with B"). Plotted values are unchanged.
* DRAFT WORDING FOR THE OWNER. Volcano plot titles, on the page, in saved files and so in the report, read "Volcano Plot: A compared with B" instead of "A_vs_B" or "groupA-groupB". Comparison keys, file names and plotted values are unchanged.
* DRAFT WORDING FOR THE OWNER. Proteomics: the quality control progress figures name each step as its page does (for example "Intensity Filter" instead of "5_intensity_filtered"). Stored step names, file names and tables are unchanged.
* DRAFT WORDING FOR THE OWNER. All omics: pressing "Save Workflow Arguments" in a session that holds no normalised table (a project opened again) no longer removes the earlier file for the integration; it says that the file on disk is the earlier one, from when, and that this Save wrote none.
* DRAFT WORDING FOR THE OWNER. All omics: a Save that is refused or fails now replaces the success text of an earlier Save on the Summary page with what happened this time.
* DRAFT WORDING FOR THE OWNER. All omics: a finished file for the integration that has no list of its contents beside it (projects made with version 0.4.1.2) is no longer deleted. A Save that writes none keeps it; a Save that writes, "Undo", saving the design again, importing and loading a session set it aside as `earlier_<name>`.
* DRAFT WORDING FOR THE OWNER. All omics, Summary page: it says when a Save is running, removes a file a failed Save left half-written, and after a Save that wrote no file for the integration names no earlier Save's file as its own.
* After a session is loaded and other data are imported, the options the session had filled show what a new project shows for those data; an option you changed yourself is kept. Before, on DIA with limpa the approach for unwanted variation went back to "no RUV", so the differential analysis ran without it; and on lipidomics, metabolomics and transcriptomics the differential page kept the loaded session's significance threshold and fold-change cutoff.
* DRAFT WORDING FOR THE OWNER. Load Filtered Session, lipidomics, metabolomics and transcriptomics: the window's own latest export with nothing changed since (table, design, formula and comparisons) is said to be already open, and nothing is touched; proteomics loads its own latest export as before and keeps the entries. Any other session file asks first where the window holds an analysis or unsaved Design entries, and says that unsaved entries will be lost. Before, entries typed on the Design page could be lost without a word.
* DRAFT WORDING FOR THE OWNER. Design page, every omic: after Quality Control, importing a design folder that differs from the saved design only in its comparisons or model formula now shows them on the page, also for a folder that holds the design file without data. Before, the page could keep the earlier ones, and Save Design wrote them back. Comparisons or a formula entered and not saved are replaced by the imported ones, and the page says so; other entries that are not saved are kept. If the project's design files cannot be written during such an import (for example, one is open in another program), the message now says that the imported comparisons are in use and the files were not updated, and Save Design writes them.
* DRAFT WORDING FOR THE OWNER. All omics: a step that leaves a group with one biological sample (technical replicates of a sample count once) now says so and names the group, whether you removed the samples or a quality filter or normalisation did, and the differential analysis does not test the comparisons that use that group, naming each with the reason; the other comparisons run and their numbers do not change. Before, proteomics, lipidomics and metabolomics tested them, and transcriptomics refused the removal and the design. Transcriptomics still needs one group with two samples. A design in which no group has two samples behaves as before. Analyses recorded before replay as they were run.
* DRAFT WORDING FOR THE OWNER. Lipidomics, metabolomics and transcriptomics: a comparison that names a group of pooled, QC, blank or empty samples only is not tested and says why; before, the page said only that it had failed.
* DRAFT WORDING FOR THE OWNER. Proteomics: the differential analysis no longer compares every pair of groups when no comparison is saved; it refuses and says "No comparison is saved. Go to Design, add one or press 'Add every pair', and save.", as lipidomics, metabolomics and transcriptomics already refused. 'Add every pair' on the Design page adds them all. Results made so before still open, are described as they were run, and can be copied and reported without a new run.
* DRAFT WORDING FOR THE OWNER. Design page: the same table imported again keeps the entries that are not saved; a changed table, or other sample columns chosen at the import, starts the page again.
* Proteomics: a chosen `.rds` file opens after an export of a session file; before, it could stop with "invalid 'path' argument".
* DRAFT WORDING FOR THE OWNER. Proteomics, lipidomics and metabolomics with technical replicates: a feature that does not vary at all around the fitted model (the same value wherever the model expects the same value) no longer enters the estimate of the correlation between technical replicates, because its rounding noise made the estimate, and the results, depend on the order of the sample columns. It stays in the analysis and the results, and the record, report and study parameters say how many there were. This applies only where such features exist: p and q values can then change slightly, and fold changes by a very small amount (at most 0.0011 log2 in our simulations), or more when the estimate crosses the 0.05 limit at which replicates are averaged. If the remaining features give no estimate, all features are used, as before. Results made with Quantile normalisation and technical replicates should be run again. The estimate made by limpa is not changed.
* DRAFT WORDING FOR THE OWNER. Loading a lipidomics or metabolomics `.rds` session now says when the session's comparisons replace the ones saved in the project, and where the earlier list was moved. Proteomics: Copy to Publication Directory remakes the session file when only the comparisons changed; a refused load says which comparisons the session opens with in a new project; a session file records the project's own list of comparisons.
* DRAFT WORDING FOR THE OWNER. After a session is loaded, the Design page lists the session's design and comparisons, also where the page held entries of the analysis the load replaced; before, it kept the earlier list and the next design save failed. After a session file ending .msdia.tar the data are held, so a changed design saves at once; an `.rds` file holds no imported data, so there a change is saved after a new import.
* DRAFT WORDING FOR THE OWNER. Proteomics: after a design save that could not write the project's files, an exported session records the list it holds. In a reopened project Copy remakes the session file when only the comparisons changed, and says so where the file is still out of date. A session without comparisons says that the comparisons on the page stay in use.
* Proteomics: a correlation filter or Skip that stops after the table has changed is now to be applied or skipped again before the RUV-III covariates or an export; before, they worked on the earlier filter's table without a message. study_parameters.txt on DIA with limpa states the RUV-III run of the table analysed.
* Proteomics (DIA, LFQ and TMT): Copy to Publication Directory in a project opened again now includes the correlation filter's QC figure of the current table; the figure of an earlier normalisation is not copied and stays in its folder; where the current table's figure cannot be found, the copy says so.
* DRAFT WORDING FOR THE OWNER. Older results files: the proteomics session file is made again after the files are moved; a move that fails says to close the program and press again; a list that cannot be written leaves no folder; one file is offered in the singular and no notice asks for it to be removed by hand.
* Proteomics: after the comparisons were changed and analysed again, study_parameters.txt still gave the fingerprint of the comparisons of the first analysis (also for a changed q-value or fold-change cutoff, and only the first of several comparisons). It now describes the analysis the record describes.
* study_parameters.txt: the q-value threshold, fold-change cutoff and significance method of the differential analysis settings are those analysed, not the shipped defaults; before an analysis they are not listed.
* DRAFT WORDING FOR THE OWNER. Session Summary, every omic: when Copy to Publication Directory or Generate Report refuses older results files (for example from comparisons changed since), a dialog now lists them and offers one button that moves exactly those files into a set_aside_before_copy_ folder in the project's scripts folder, then copies or makes the report. Nothing is deleted.
* Installed application, lipidomics and metabolomics: running the normalisation and the correlation filter again with the same settings no longer leaves Export, Differential abundance and Save refused as if the table were not the last normalisation's.
* DRAFT WORDING FOR THE OWNER. After a step that fails: lipidomics, metabolomics and RNA-seq say a failed figure step did not save its figures (not its result); the proteomics correlation filter's refusal no longer says the Quality Control table changed when a run only did not finish; RUV-III covariates saved before a failure keep the Normalisation mark; and a proteomics correlation filter that changed the table and then failed sets the later steps back.

 * DRAFT WORDING FOR THE OWNER. Lipidomics, metabolomics and transcriptomics: each saved table now keeps the list of the steps that made it, so the analysis record, report and study parameters list exactly those steps, in the order done, with each run's own settings and row counts. A step run twice is described once for each run.
 * DRAFT WORDING FOR THE OWNER. Lipidomics and metabolomics: after "Undo last step" back to a table of an earlier run, the integration input and the RUV diagnostics are never taken from the later run. In a project saved by an earlier version, where that run can no longer be read, no integration input is written and no diagnostics are shown.
 * Lipidomics, metabolomics and transcriptomics, known limit for projects saved by an earlier version (or continued in one) only: when a quality control step is pressed again, after "Reset to Pre-Normalization" or followed by "Undo last step" (for example "Resolve Duplicates", "Finalize QC", "Resolve Duplicates", then Undo), the analysis record, report and study parameters can leave out some of the earlier quality control steps. They do not list a step that was undone. They then say "Some earlier quality control steps are no longer recorded because they were run again or undone.", and a quality control step that may have made the table and is not listed is reported as not recorded, never as not applied. A step that was undone may then also read as not recorded.
 * Lipidomics and metabolomics: where "Undo last step" reaches a table of an earlier normalisation run whose normalisation steps can no longer be identified, "Save Workflow Arguments", copying and the report are now refused with a plain message (run the normalisation again, then the differential analysis). Before, they completed, without those steps.
 * Lipidomics, metabolomics and transcriptomics: "Undo last step" goes back one step in the order the steps were done. Before, after a step had been run a second time (for example after "Reset to Pre-Normalization") an Undo could skip back further than one step, or bring back a newer table than the one it left, and a report made then could say that RUV-III had not been applied.
 * Lipidomics, metabolomics and transcriptomics: after "Reset to Pre-Normalization" the analysis record, report, study parameters and integration input now describe only the steps that led to the analysed table. Before, they could name a step the Reset had undone (for example RUV-III after a second run without it). The RUV diagnostics page and its recorded numbers could also still be those of the undone run. Differential results were not affected.
 * Design page: "Set sample type" pressed with no sample picked now says to pick samples first.
 * Normalization, differential analysis and (DIA) the peptide replicate filter and imputation: when samples of one group would be analysed as one sample only because their replicate number is missing (possible in designs saved or sessions made by earlier versions), these steps are now refused, naming the samples and what to do. Projects and sessions still open.
 * Design page: a saved design that is opened again or imported is listed without the extra `tech_rep_group` column.
 * Design import and Save: a design in which samples of one group would be analysed as one sample only because their replicate number is missing is now refused, naming the samples. Before, RNA-seq counts of such samples were added together.
 * Design page: an empty, non-whole or below-1 replicate number is now refused by Assign and by Technical Replicates, with nothing changed. Before, proteomics and RNA-seq designs could be saved with samples that had no replicate number.
 * DRAFT WORDING FOR THE OWNER. Design page: samples picked right after an Assign are no longer dropped from the "Set sample type" box by the page's own refresh, and the page now says how many samples were set and which.
 * Design page: Reset "Sample names only" no longer ends the session when no sample has been renamed; it says that nothing was reset. An error inside a reset or a rename now leaves the design as it was and shows a message.
* DRAFT WORDING FOR THE OWNER. Design page: a comparison chosen right after a change to the groups is no longer emptied by the page's own refresh, and Add Contrast now says why when it adds nothing.
 * DRAFT WORDING FOR THE OWNER. After a session is loaded, the Session Summary no longer offers the report or shows the copy status of the analysis before the load, and the Enrichment and Session Summary steps are marked as the loaded session has them. Files already saved stay in the project folder.
 * DRAFT WORDING FOR THE OWNER. Proteomics: reopening your own project and loading its newest session no longer asks to move files aside after a summary, a report or a copy. It still asks when the results or normalised data in the folder differ from the session, and says that they come from a later analysis.
 * DRAFT WORDING FOR THE OWNER (VAL-1254). Proteomics: data imported after a saved session was loaded are now the data analysed; before, saving the design could say that nothing had changed and keep the loaded results. An earlier saved session can be loaded again after files were moved aside, also with filtering figures in the run folder. A correlation filter that cannot run because the page holds no normalised data says so.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). A saved session records which sample each renamed design name belongs to, in every omic. Loading a proteomics session keeps a formula saved in the project after the session was exported; it is not moved aside.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). Transcriptomics can now be saved and continued later, as the other omics can: 'Export Normalized Data' on the Normalization tab saves the analysis (counts, design with the summed technical replicates and the unwanted factors, settings and figures), and 'Load Filtered Session' on the Differential Expression tab opens it again, in the same project or a new one. The load also puts the RUV option and number of factors of the saved run and the test and thresholds of the saved differential analysis back on the page. A session loads without a question into an empty project or the project it was saved from; if that project holds newer files or work, you are asked first and they are moved, complete, into a folder named replaced_by_session_load_ and the date and time. A project that holds a different analysis is not changed. From the project's scripts folder a session holds only the files the app writes; from the quality control, publication figure and differential analysis result folders it holds the files found there, including any you put in them. R and R Markdown files, including an edited report template, and hidden files do not travel and are never written from a session file. A damaged file or another omic's file is refused and the open project is not changed.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). Lipidomics and metabolomics: an analysis continued from a saved session now keeps the earlier steps in its record. 'Export Normalized Data' also saves a complete session file (ending .msdia.tar) beside the .rds files, which are written as before, and 'Load Filtered Session' takes it, or a file you choose. Sessions saved by earlier versions still load; they hold the normalised table only, so their record still starts at the load.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). Lipidomics: a session file whose assay names do not match its data is now refused before anything is loaded, as for metabolomics; the open analysis stays as it was.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). Pressing 'Load Filtered Session' while the chosen session file is still uploading now says so and loads nothing, instead of loading the project's last export.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). Lipidomics and metabolomics: after a load, the internal-standard tables show the values before normalisation and the standards selected in the run; a session that holds only normalised values shows no table and says why.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). The design tab keeps the saved order of groups and factors after a load. A load that moves files aside says which step writes the summary files, and a transcriptomics session saved in another project says which one.

 * Lipidomics, metabolomics and RNA-seq (VAL-1254): a load can no longer mix a saved analysis with another one. A project that holds a different analysis refuses the file and changes nothing; over the project's own analysis you are asked when files would be moved or work is not exported, and its differential results, figures, summaries and integration input are moved into a replaced_by_session_load folder; an unchanged project loads its own file without a question. A saved .rds file records no project identity: in a project that already holds an analysis it is accepted only from that project's own session folder (with a question, also after the project was renamed or copied; an identical copy of one of that folder's files, chosen from somewhere else, counts as that file), and elsewhere it is refused; load it into a new, empty project. A later import's tables are moved aside with the results, and the load writes the design matrix and comparisons from the file, so that the report finds them.

 * After a load the Normalization tab shows the settings the run used, and a new export records them instead of the page's defaults. After a saved .rds file, the unwanted-variation (RUV) design, the offset and the internal standards it holds are kept in the export, the study parameters and the report; a setting an older file does not hold reads "not recorded" in the export, and a file that records nothing about RUV reads "not recorded" in the report, not "not applied"; a run without between-sample normalisation is reported as such. A saved .rds file without a data table, or a damaged one, is refused with a plain message before anything is changed. The internal-standard tables are shown for an assay without an annotation column.

 * DRAFT WORDING FOR THE OWNER (VAL-1254). After a saved session is loaded, the step bar ticks the steps it holds, the Normalization tab shows the run again (where the session file holds it) and the message says what to press next.
 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). RNA-seq: when no unwanted variation was removed, the figures, their titles and the log no longer name RUV.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Lipidomics, metabolomics and transcriptomics: a numeric identifier column no longer stops differential analysis; identifiers are read as labels.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Loading a saved differential-analysis session asks first when results are open, and no longer ends the session on a finished analysis.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Lipidomics and metabolomics: the heat map and interactive volcano work when the normalisation method is None.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Lipidomics and metabolomics: a feature without a value no longer removes the interactive volcano; the page says how many are not shown.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Results tables: the buttons say that they copy or save the page on screen, and a table cut by Max Rows says how many rows there are.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Where Storey's q-value could not be calculated, the page and the saved results say that the q-value column repeats the Benjamini-Hochberg values.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Differential analysis: the help text under the choice of test follows the test chosen.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Differential analysis: the status line says which comparisons will be tested, or what is still missing.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Lipidomics and metabolomics: the heat map legend names the scale that was drawn.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Lipidomics and metabolomics: where nothing passes the threshold, the page says so in plain words and how to see every row.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Lipidomics and metabolomics: plot labels tell features apart, and a lipid class column is headed as a class.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Proteomics results files: the columns that were named raw. are now log2_before_normalisation. and hold the values after quality control and before normalisation; where those are not available the columns are left out and the app says why. Statistics are unchanged.

 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). Result figures have a description for screen readers; a volcano plot's description gives the counts it shows.
 * DRAFT WORDING FOR THE OWNER (UX audit, differential analysis). "Load Filtered Session" now asks before loading saved data that another project wrote, naming that project and the date; where an older file records no project and is not in the open project's folder, it says so. Saved proteomics sessions now record the project that wrote them.

 * In lipidomics, metabolomics and transcriptomics, Quality Control opened before the design was saved now shows its steps once the design is saved. Before, it went on saying to complete the Design Matrix step.
 * A button pressed just as the step before it ended was sometimes ignored without a message (for example 'Copy to Publication Directory' straight after 'Generate Report'); a button is now free again as soon as its step ends.
 * Proteomics: for a design saved without comparisons, 'Copy to Publication Directory' writes the contrasts table with the pairs the differential analysis compared (it listed the table as not copied), and the analysis page and the report say that every pair of groups was compared.
 * Differential analysis, all omics: when a later run is refused or fails, the earlier results stay and the status area says, until the next successful run, why, and which formula and q-value threshold the results shown are from. A comparison that names a term the model does not have is named in the reason.
 * Settings file before any differential analysis: the RUV section says what will be in the model and prints no standard errors or test. Summary copy: a refused copy says the earlier report is still in the results folder, and the request for a new report goes once one is made.
 * DRAFT WORDING FOR THE OWNER. "Revert" and "Undo last step" stop at the saved design. In lipidomics, metabolomics and transcriptomics "Revert" now says "There is no quality control step left to undo. The data are as they were when the design was saved.", and the processing history follows a "Revert" at once. Before, one press more than there were steps lost the design, and the next step stopped with an error; in proteomics "Undo last step" was offered on the saved design with the same effect.
 * Installed application: the message that a waiting step did not run stays on screen until it is closed; it vanished at once.
 * In lipidomics, metabolomics and transcriptomics a second "Apply Filter" is now refused until "Revert" is pressed, as in proteomics Quality Control. Before, it filtered the already filtered table again while the history showed one filter; results differ only for users who applied the filter more than once without "Revert".
 * DRAFT WORDING FOR THE OWNER. Installed application: while a processing step is running, the buttons that would change the data, the project or the saved analysis now do nothing and name the running step and say, for example, "The lipidomics normalisation is still running, so nothing was done. Press the button again when it has finished.": "Finalize QC", "Apply Correlation Filter", "Skip", "Reset to Pre-Normalization", "Revert", "Save Design", importing data or a design, and "Load Filtered Session", for every omic (proteomics included). "Finalize QC", "Apply Correlation Filter" and "Skip" are also greyed out meanwhile, with "Please wait: a step is still running..." under them. Before, such a press could lose the expression filter while the page said "QC complete", stop a normalisation part-way, leave the page ready for analysis with an earlier run's result, or end the application (loading a saved session during a normalisation). Skip pressed while only the picture on the Correlation Filtering sub-tab was being prepared no longer shows "the table or the project changed while the step ran" (the skip had worked). Results do not change. This covers every button that changes a table, saves or writes results, including a second press of the step that is already running. A step button is also held from its click until the application is idle again, so that a double click does not run a step twice. The message names the running step and disappears when no step runs.
 * DRAFT WORDING FOR THE OWNER (UX audit, figures). Saved PDF figures keep Greek and other letters that R's standard PDF device wrote as dots (for example "α-tocopherol"), in proteomics, lipidomics, metabolomics, transcriptomics and integration. Where R has Cairo graphics, ordinary letters in these PDFs are now set in the system's sans-serif font instead of Helvetica; size and layout are unchanged.
 * Proteomics, after a second import that was cancelled or refused: differential analysis results that an Undo had set aside stay away, and a project file that could not be restored is named, with what to do. On DIA with limpa, an undone accession cleanup no longer stays in the recorded settings.

 * After a new data file replaces the old one, the blank and empty samples removed from the earlier file are no longer listed as removed from the analysis.

 * DRAFT WORDING FOR THE OWNER. Lipidomics, metabolomics and transcriptomics import: identifier and name columns are kept as the text written in the file. Before, an identifier column that looked like numbers was read as numbers, so that different identifiers could become one (identifiers of 16 digits or more, 1.10 and 1.1, 1e5 and 100000, 5.0 and 5), and the duplicate step then kept only one of those rows. A project imported with such identifiers has to be imported again.
 * DRAFT WORDING FOR THE OWNER. Processing steps now run in a project folder whose path has a space (for example "My data"), on Linux and macOS and on Windows disks that have short (8.3) names switched off, in the installed app too. Windows disks with short names were not affected. Before, on the affected systems every step stopped with "the step's process stopped before it finished": R cannot start with a space in the path of its temporary folder, and a step's temporary folder was made inside the project. For such a path it is now made in a private folder outside the project (in /var/tmp; on Windows in the computer's temporary folder) and removed again; for a path without a space nothing changes, and no result changes. The installed app also starts where the Windows temporary folder itself has a space and no short (8.3) name (a user name with a space), by making a private folder under ProgramData; where it cannot, it says so before the window's first page. If the application or the computer stops without closing it, a temporary folder can stay behind with copies of data from the step that was running: the installed app removes its own ProgramData folder at its next start, and records in its log one it cannot remove; a folder in /var/tmp is removed by a later start of the package by the same user. The old script function createOutputDir() now keeps its backup copy for folder names with spaces and on Windows.
 * DRAFT WORDING FOR THE OWNER (UX review G1-30). A sample can be marked as pooled, QC, blank or empty (all omics), in a new box above the design table on the Design page. Names with the word pool, qc, blank or empty are suggested, and Save asks you to confirm them or keep every sample as an ordinary one: nothing is removed or left out on a name alone. A name that also says control, vector, beads, KO or similar is not suggested. A name that says only solvent can be a blank or a vehicle control: it is asked about and no type is suggested. Pooled and QC samples stay in the plots, normalisation and imputation, and are left out of the filter decisions and low-intensity cutoffs, of the estimate of unwanted variation (RUV; they still get factor values and are corrected like the other samples), of the differential analysis, so no comparison against them is offered, and of the input for combining omics; taking the mark off makes them ordinary samples again. Blank and empty samples are removed when the design is saved. Results change where a sample is marked, and where you confirm that a group named Pool, QC or Blank holds ordinary samples: its samples then count like any other when the RUV control features are chosen by ANOVA, in the lipid and metabolite intensity filter and in the protein and peptide correlation pairs, where the group name used to leave them out. A sample you have called ordinary is not asked about again in the same session when it moves to another group. A project saved earlier behaves as before until its design is saved again. Sample Matching says which samples an omic left out for their sample type, instead of calling them missing, and names a saved input that still holds them.
 * (ledger VAL-1260). The warning that the estimated unwanted factors (RUV) follow your groups is now worked out from the ordinary samples only: pooled and QC samples are left out of its statistic, on the page and in the report, in every omic. No factor, normalised value or differential result changes, and nothing changes where no sample is marked pooled or QC.
 * Accession Cleanup with the method "sum" now adds the values of one protein's rows on the original scale and takes log2 again; it added the log2 values before. Results change where "sum" is chosen.
 * Protein Replicate Filter (DIA, LFQ, TMT) now requires at least 2 values in each of as many groups as "Min Groups Required" on the Protein Intensity Filter tab. It was always 2, which removed proteins that the number 1 had been set to keep. Results do not change unless that number is not 2. The Replicate Filter page says which number this run uses.
 * DRAFT WORDING FOR THE OWNER. Push to GitHub: folders holding earlier copies of the design and data, and `data_cln.tab` in any subfolder, are no longer sent. If one cannot be left out, the push stops before anything is created and names it.
 * DRAFT WORDING FOR THE OWNER. A `*`, `?`, `[` or `]` in an assay or project folder name is no longer read as a wildcard when files are replaced or removed, so no other file is deleted with them. Nor is a file of such a folder read from the folder its name matches (a project "Study [1]" beside "Study 1"). A folder named like "batch=2" no longer replaces the batch (or other same-named) column of saved tables and PSM files read from it with "2".
 * DRAFT WORDING FOR THE OWNER. Lipids and metabolites: a loaded session now brings its own record of renamed samples. A session saved earlier carries none: after the data are imported again, assign the groups again.
 * DRAFT WORDING FOR THE OWNER. Design page: date and time columns of a design are read as text, so such a design saves. A Save that fails now leaves the earlier design in use, on disk and in the session; before, the project's design files could already hold the new design while the analysis used the old one.
 * DRAFT WORDING FOR THE OWNER. Design page: opening the project's own saved design folder and pressing Save Design no longer garbles the sample names held in the session (in RNA it could stop R). The files on disk were right.
 * DRAFT WORDING FOR THE OWNER. Design page, a project of an earlier version whose data are imported again: the names a saved design gave the samples are worked out from the data held before the import; where they cannot be, "Undo changes since the last save" says so and changes nothing. Before, it could put samples under the wrong names without a warning, and Save could say nothing had changed.
 * DRAFT WORDING FOR THE OWNER. After data are imported while a design is saved, every page says that the new data are not in use until the design is saved. A refused Save Design now stays on screen until the button is pressed again or a design is saved.
 * DRAFT WORDING FOR THE OWNER. After "Load Filtered Session" in a reopened proteomics, lipidomics or metabolomics project, the Design page lists the saved samples, groups, comparisons and formula. Where the imported data are not in the session, the page says to import them on the Setup & Import tab. After that import the saved groups are put back only where the project records which sample each saved name belongs to; otherwise the page says the design was not filled in.
 * DRAFT WORDING FOR THE OWNER. Opening the project's own design folder keeps the record of the import choices; a folder whose manifest.json names samples its data do not hold is opened without that record of renames.
 * Design page: "Undo changes since the last save" gives each saved name back to the sample that had it, also after the project is reopened or the data are imported again; it no longer puts names on samples by name alone. Where the samples cannot be matched for certain, proteomics says that the last save was not restored and to open the saved design folder.
 * Design page (lipidomics, metabolomics, transcriptomics): after the data are imported again, the saved design is filled in on the samples it was made with, also when samples had been renamed or swapped; if that cannot be told for certain, it is not filled in and the page says so.
 * Design page (proteomics): opening a saved design folder now takes the folder's table with its design, so a folder in which names were swapped keeps every sample's values and group, and a new project opened from a folder lists its samples and saves. Older projects get their saved names back with "Undo changes since the last save" when each sample can be told apart by its values.
 * Design page: a new sample name that is a column of the data is refused at the rename, in proteomics too and in any letter case.
 * Differential analysis (transcriptomics): comparisons of groups such as `group1` and `group2` in older projects no longer stop as "not estimable"; the study parameters file no longer prints a typed formula before an analysis has run.
 * Design page: a design saved without comparisons no longer brings the deleted comparisons back when it is opened again.
 * Design page: "All changes" returns to the imported sample list, a new "Undo changes since the last save" goes back to what you saved, "Sample names only" changes only the names, and no imported sample is left out of the list without being shown.
 * Design page (lipidomics, metabolomics, transcriptomics): a renamed sample can now be saved and reopened, and each sample keeps its own values when the saved folder is opened in another project; a rename that would give two samples the same name, or the name of another column of the data, is refused.
 * Design page: comparisons of groups whose names start with "group" are read back correctly; a batch column of numbers no longer stops the save; the study parameters file of a transcriptomics project states the formula that was fitted.
 * Design page: the third factor's labels are kept when a design is opened again; a design with groups but no factor columns offers the group names as labels.
 * Design page (transcriptomics): the model is shown read-only, and text typed in the old formula box, now or in a saved project, no longer stops the analysis.
 * Standalone design applet: it opens with the folders that `setupDirectories()` creates.
 * Design page: each save gives one message, saying what was saved, or that nothing was saved and why; a proteomics design that is refused is no longer shown as saved.
 * Design page: proteomics, lipidomics, metabolomics and transcriptomics show the same help texts, reset choices and reset confirmation.
 * Design and Normalization pages: they say when an entered batch or TMT plex is not in the statistical model.
 * Proteomics import with "Sanitize Sample Names": the design page no longer shows the old names, and the message gives an example of the change.
 * Design page: a comparison of a group that no longer has samples is marked, can be removed on its own, and is not saved.
 * The differential analysis fits the model you asked for (proteomics, lipidomics, metabolomics). Two faults are repaired. (1) The model formula typed or saved on the Design page was not used: lipidomics and metabolomics analyses started with `~ 0 + group` whatever the design said, and so did proteomics after a saved design folder was opened in a new project. (2) After a saved or imported design was opened, batches numbered 1, 2, 3 (and dates) were read as measured numbers, so the model fitted one straight line across them instead of one level per batch. Batch, group, factor and technical-replicate-group columns are now read as text, as typed ("01" stays "01"); other columns of a design file (for example an age) stay numbers. A formula edited on the analysis page is now also written to `config.ini` and shown on the Design page.
   * Earlier results that can differ (v0.9.0 to v0.9.2): lipidomics and metabolomics analyses of a design whose formula was not `~ 0 + group`; proteomics analyses of a design folder opened in a new project; any analysis with batch in the formula run from a saved or imported design whose batches are three or more numbers or dates.
   * To check an old project: compare the formula in `analysis_record.json` (the one fitted) with `formula_string` in the design folder's `config.ini` (the one saved). For batches, look in `design_matrix.tab` for a `batch` column of three or more numbers or dates, with `batch` in the formula of an analysis started from a saved or imported design. An affected analysis must be run again.
 * Integration, Sample Matching: the page says that samples are paired by group and replicate number and warns where a sample is missing in an omic, one run name stands in two rows, or a group is spelled two ways, and says that it cannot detect every wrong pairing; every Design Matrix tab asks for the same group and replicate number across omics. How samples are paired is unchanged.
 * Integration: when a sample table is confirmed after the training, Model, Results, Enrichment and Record say that the results are for the earlier table, and those steps open again.
 * Integration: "Import selected data" asks before it removes a confirmed sample table or a trained model, and is off while an import runs.
 * Integration: the warning about a factor that follows the overall level no longer turns into its opposite when only some factors are shown, on the page and in the report.
 * Integration: the record and report are not written, or reported as saved, while the model's results are not saved; the Record tab says what to press.
 * Integration: a sample table with accented names is confirmed; names read from a file that is not Unicode are shown for checking; the design and match files are written together or not at all.
 * Integration: a model of an earlier sample table is named in the record, the report, the enrichment results and on co-regulation.
 * Integration: a sample table saved as Unicode text or Windows text is read; an unreadable upload, or a file that cannot be written (for example open in Excel), no longer ends the session.
 * Integration: a refused enrichment says why on the page.
 * Integration: the project is searched again each time the page is opened.
 * Integration: the step bar uses the tab names, marks Enrichment and co-regulation as optional and ticks co-regulation when its grid is drawn.
 * Integration: the "DRAFT" marks are gone from the pages and the report, the pairing text speaks of groups, and an untested pairing shows its reason without an empty table.
 * Integration: internal test names are no longer printed under the tables.
 * Integration: result boxes are announced to screen readers, figures carry a text alternative and the green boxes are darker.
 * Integration: the co-regulation legend and the integration entries of these notes carry no DRAFT mark.
 * Integration: the Model tab and the record say that the cut-off for the lowest RNA expression was calibrated on bacterial RNA data and is used for every organism; no value changed.
 * Integration: a model can be trained when sample or feature names hold accented or Greek letters. The model file (model.hdf5) then holds stand-in names, and model_names.tsv beside it gives the real ones.
 * Integration: pressing "Search again" before the list has caught up no longer unticks data sets.
 * Integration: group names that differ only in capitals, spaces or punctuation are asked about only when one of them has no run in some omic.
 * Integration: the record workbook of an out-of-date model says so; the reason a pairing was not tested stays in one line of its table; a sample table confirmed without an uploaded match keeps an earlier match file as integration_sample_match_earlier.tsv (only the latest earlier match file is kept).
 * Integration: PDF figures keep Greek and accented letters, which were written as dots; a record saved for a model without stand-in names removes an earlier model_names.tsv.
 * DRAFT WORDING FOR THE OWNER (UX audit G1-36, owner decision P-2). Desktop app: closing the window now asks first while a step runs, and when finished steps were not exported. The question names the analyses and the button that keeps each. A saved or opened DIA peptide checkpoint and a new differential analysis on exported results do not bring the question back; a second import does, and so do comparisons saved after the export. On Linux, a termination signal ends the app without the question.
 * DRAFT WORDING FOR THE OWNER (UX audit G6-01). Desktop app: when the page stops working or does not answer for 30 seconds, a box says what is kept and offers to restart or close. The open analysis cannot be continued. Only one of these boxes is shown at a time, and File > Open the project folder also works while the page does not answer.
 * DRAFT WORDING FOR THE OWNER (UX audit G6-03, G6-04). Desktop app: one message, naming the two log files, when the analysis engine does not start or stops; a message about memory when less than 4 GB was free at start; a waiting page with a moving sign and the usual start time.
 * DRAFT WORDING FOR THE OWNER (UX audit G6-05). Installers: Windows opens the app after installing, and uninstalling says what stays; Linux checks for an open copy, missing libraries and free space, names other installed versions, and keeps the menu entry working after removing one.
 * DRAFT WORDING FOR THE OWNER (UX audit G6-06 to G6-09, G6-12). Desktop app: the window's size and the light or dark choice are kept; File > Open the project folder; a message after a file is saved; a menu on right click; a start while the app is closing starts it again; the logs of the last 20 starts are kept.
 * DRAFT WORDING FOR THE OWNER (UX audit G6-11). A new project on a disk without file locks (many network folders) is now refused at setup, with the reason, and an existing project on such a disk is not opened (proteomics, lipidomics, metabolomics, transcriptomics and integration): copy it to the computer's own disk. On a disk without hard links (exFAT and FAT32 drives) setup warns that new DIA and DIA with limpa imports do not work there, and such an import is refused before any work starts; LFQ and TMT imports run; an exported DIA session can be loaded and analysed there, but peptide quality control does not work, so copy the project to the computer's own disk. The default folder on Linux is now MultiScholaR in the home folder.
 * UX audit G6-15: choosing "Summary plot (PNG)" or "(SVG)" in the interactive volcano no longer shows the app's home page inside the plot.
 * DRAFT WORDING FOR THE OWNER (UX audit G1-36). Windows installer and uninstaller: when the app is open, the question before it is closed now says that a running step is stopped and that work which was not exported is lost.
 * DRAFT WORDING FOR THE OWNER (UX audit G6-09). Desktop app: the system's file window shows the file types the box takes first, with "All files" as second choice.
 * UX audit G6-08: a figure or table saved from the interactive volcano is named after the omic, what it shows, the assay (lipids and metabolites), the comparison and the date, with letters of every alphabet and "+" kept (before, "vega-export" and "glimmaTable"), and a table saved with a CSV or Excel button is named after the table.
 * Differential analysis, lipidomics, metabolomics and transcriptomics: "Save All" on the interactive volcano's table now saves every row; before, nothing happened.
 * UX audit DX-7: a table saved with the CSV button is no longer named "MultiScholaRDesign Matrix Builder.csv".
 * DRAFT WORDING FOR THE OWNER (UX review, shell). With a project open, Start Analysis now asks: go on with it, or start another project. Starting another closes the open one and loads a fresh page, so the second project gets its own folder and the first project's files stay as they are. Before, the app went on in the first project's folder and could overwrite its results.
 * DRAFT WORDING FOR THE OWNER (UX review, shell). With two or more omics each menu entry shows its own page (before, all analyses stood under each other on every page); an omic added later no longer redraws the pages that are open.
 * DRAFT WORDING FOR THE OWNER (UX review, shell). The app can be used with the keyboard to choose omics, go back to earlier workflow tabs and close windows and messages; focus is visible; windows, tiles, tabs and messages are named for screen readers (not tried with a screen reader).
 * DRAFT WORDING FOR THE OWNER (UX review, shell). Text, buttons, tabs, message boxes and box edges have more contrast, most of all in the dark theme; the closed log box is only its header; long button texts wrap.
 * DRAFT WORDING FOR THE OWNER (UX review, shell). Home says which file each omic takes; reopening a project folder now says that earlier steps do not open by themselves and what can be continued; the project setup window shows where the project will be created and keeps folder messages only while they apply. "Use the folder of an earlier project" fills in its label and folder; an omic with nothing imported can be unticked; a new experiment label must be usable as a folder name; a flagged sample says "Check".
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). Proteome Discoverer TMT: an 'Abundance:' column that cannot be read as a channel with a sample name is no longer left out without a word: the app names each such column with the number of rows that hold values and asks whether to keep the unnamed channels under their channel names, import without them, or cancel; the answer is recorded with the import. A call of importProteomeDiscovererTMTData() without unread_channels refuses such a file and names the columns. Two-letter channel names (for example 128ND) are read (not yet confirmed against a real export). The same holds for the PSMs table.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). Proteome Discoverer TMT: a protein table with several plexes (F1, F2) now fills the batch from the F number (where at least one F number holds two or more channels), as a zip of files already did, so the plex is part of the default model for such projects when it can be separated from the groups (the Data Summary says when it cannot); the Data Summary names each batch with its file or F number and says how to empty it. The same channel and sample name in two plexes no longer stops the import. Where all channels and sample names of one F number are also in another, the app asks whether these are different samples or the same samples measured several times, and imports only the former; importProteomeDiscovererTMTData() needs repeated_plexes = "different_samples" for such a file. Projects with one plex are unchanged. Where the headings carry several F numbers that are not taken as plexes, the Data Summary says so and says where to enter the batch.
 * DRAFT WORDING FOR THE OWNER. Proteome Discoverer TMT: two or more columns with the same channel and sample name are refused in plain words, naming each (channel, sample name and F numbers) and saying what to do in Proteome Discoverer.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). Proteomics import: a second import that fails, or whose organism window is cancelled, leaves the project as it was (before, it emptied the import and closed the Design page) A refused or failed import no longer shows the earlier success message under its own.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). Proteomics import: the file card is red when the import would stop (no TMT channel heading that can be read, several rows per protein in a FragPipe table, no DIA-NN quantity column, MaxQuant columns written 'intensity.'), with a message for label-free and rewritten TMT headings. A tab- or semicolon-separated TMT protein table with decimal commas is refused with that reason (before, it could be refused as lacking 'Accession'). After a failed second import, or Cancel in the organism window, the Design page keeps what was assigned but not yet saved.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). LFQ: a FragPipe peptide table is refused at import with the name of the file to choose.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). TMT: a single Excel file or a quoted text file is now recognised.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). Import: the format card no longer shows a percentage; it says whether the file has what the reader needs (all omics), and for RNA counts how many genes and samples will be read.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). LFQ: the Data Summary names the quantity read and warns when the ticked LFQ (or MaxLFQ) intensities are not in the file.
 * DRAFT WORDING FOR THE OWNER (UX review round two, proteomics import). Taxonomy ID: the import page says what to enter and refuses a number that is not a positive whole number; the enrichment page lists common numbers and says what happens for organisms outside g:Profiler's 13.
 * Lipidomics and metabolomics: the analysis record now gives the formula that was fitted, with the batch when it was in the model, and the settings file no longer says the batch is a term of the differential model before a differential analysis has run.
 * Summary tab: after "Copy to Publication Directory" the earlier report's download button is removed and the page asks for the report again (it pointed at a file the copy had moved to the backup folder). The limpa report no longer places a figure stage before or after a sample-correlation filter that was skipped, and one factor is printed as "1 factor".
 * Reports describe the RUV design that was run: the RNA report no longer describes the grid search of earlier versions for a new design; lipid and metabolite reports print the batch in the model formula; the batch alone in the model is no longer worded as a correction that failed; DIA, LFQ and TMT reports no longer say "batch correction" where the uncorrected values were tested with the factors in the model.
 * Report states an unwanted-variation (RUV) design from the analysis record, so a design that found no factor is described as such, with the reason, and an earlier run's wording is not carried over. The differential analysis paragraph takes its matrix, formula and RUV factors from the record: it no longer calls uncorrected values "RUV-III corrected", or names factors that were not in the model.
 * Report now says when the publication folder's copy of study_parameters.txt could not be replaced, and adds its note about a missing analysis record without risking the finished file. When the project's scripts folder cannot be written to, it says so and names the folder.
 * A report no longer describes internal standard normalisation, log transformation, between-sample normalisation, RUV correction or sample removal as done when the step was never applied or was undone; before, lipidomics and metabolomics reports could take these from an older settings file.
 * A report whose analysis record holds only refused comparisons now says that no differential analysis result is in the project and names each comparison that was not tested, with its reason.
 * A report of a project without a differential analysis result now says so, and no longer describes a test, a model, thresholds or enrichment.
 * A report no longer prints a default number of RUV-III components, or another default value, for a step that was not run, and says that the batch-effect checks are not recorded when they are not.
 * Reports state the accession cleanup's delimiter, method and protein-group counts from the analysis record, and a settings group with the same title as a section no longer empties that section.
 * Reports say a zero was read as missing only for the import that did that; an older log2(x + 1) import is described as such, and RUVs genes are called filtered only when the expression filter ran.
 * DIA reports name samples left out at the protein roll-up, and without a record no longer state the roll-up method or the batch-effect checks as facts.
 * Lipidomics and metabolomics reports state the empirical Bayes settings the analysis ran with, say when internal standard normalisation is not recorded, and metabolomics reports give the number of significant metabolites. For that, Copy to Publication Directory for metabolomics now also copies the significant-metabolite counts and their figure.
 * Reports no longer print NA, "(not recorded)%" or "a adjusted", and names with square brackets are printed as they are.
 * DRAFT WORDING FOR THE OWNER (report, differential abundance). Reports name the abundance matrix the model was fitted to; none calls it adjusted when nothing was corrected.
 * Reports no longer say a normalised matrix was used when RUV-III was not applied, and the lipidomics and metabolomics step counts leave out a normalisation step that applied no method.
 * Reports print the branch and commit only when they are recorded.
 * DRAFT WORDING FOR THE OWNER (report, FASTA). The protein annotation sentence names the supplied FASTA file and its header format instead of a standard database.
 * RNA-seq reports show no "Figure not available" line for a figure that was never due, and a RUV run with k = 0 is described as adding no factor.
 * A report is now made when only the analysis record cannot be made: its first line and the page say so.
 * A report made without the analysis record now says "not recorded" for the model formula, RUV, the cutoffs, the false discovery rate, the fold-change threshold and the residual degrees of freedom, in every omic. It used to print values that may be defaults, such as "RUV-III correction was not applied".
 * Lipid and metabolite reports no longer say that internal standards were retained when it is not recorded whether they were removed.
 * A proteomics report now says so when the design has technical replicates and the results do not record how they were modelled.
 * A report is no longer made without its settings when study_parameters.txt is open in another program: the page names the file and says to close it and make the report again.
 * The message about an outdated Save now names the enrichment analysis, and after a stopped copy the Report button says to copy again.
 * study_parameters.txt no longer lists a default normalisation method or RUV-III k that the analysis did not use.
 * Transcriptomics: the copy log no longer marks the RUVIII before-and-after figure as failed when the export that makes it was not run.
 * Proteomics: when a differential analysis is run again with settings used before, its record keeps the replicate correlation and replicate decision of that analysis, not of the last one run.
 * Proteomics: opening a session file names a project file as differing, or a file as not restored, only when the session file holds that file.
 * The summary page no longer says "Arguments saved" after the analysis has changed since the Save.
 * The notice that study_parameters.txt was not written is shown only when writing it failed.
 * Copying again after a report made without "Save Workflow Arguments" keeps the report's settings file for the same analysis; the placeholder file now says that Save was not pressed.
 * Proteomics: opening a session file without protein counts no longer leaves the previous analysis's counts in place.
 * After reopening a session, running the same differential analysis again no longer makes 'Copy to Publication Directory' ask for a new Save (DIA, label-free, TMT).
 * A session file now brings back the protein counts, so that a Save after reopening keeps them in study_parameters.txt.
 * With 'Save Workflow Arguments' never pressed, the page no longer says that the arguments were saved after a copy or a report.
 * Transcriptomics: the copy no longer reports the RUVIII before-and-after figure as not copied when no RUVIII export was run.
 * DRAFT WORDING FOR THE OWNER (report, enrichment list). A report with an enrichment workbook no longer prints two false lines saying that a saved result table could not be read.
 * After a report made without 'Save Workflow Arguments', the settings file in the project's source folder is left as it was before, so that a later copy cannot publish the settings of an earlier analysis; a settings file that could not be written is now said on the page.
 * Opening a session file in a project that holds its own settings file or analysis record keeps both of the project's (none of the session file's is put beside it) and names the kept files on the page.
 * A copy that reports a failed results workbook now also names the other files that were not copied; a session file that could not be published during a copy no longer leaves an extra archive in the source folder.
 * DRAFT WORDING FOR THE OWNER (report, quality-control sentences). The method text of the reports now says what the analysis did, read from its saved record. A quality-control step that was not run is said to be not applied (before, the DIA-NN, DIA with limpa, LFQ, TMT and RNA reports described the filters, the accession cleanup and Duplicate Removal as done whatever had been run); the sample quality filter and Duplicate Removal give their counts, including none; a fact the record does not hold is said to be not recorded.
 * DRAFT WORDING FOR THE OWNER (report, DIA peptide intensity filter). The method text now gives the rule the app applies, from the recorded settings (threshold percentile; runs per group and groups in which a peptide had to be observed, or every run of every group). It said that a peptide was removed when 50% or more of the samples were below the threshold, which is not the rule.
 * DRAFT WORDING FOR THE OWNER (report, peptide quantities). The DIA reports said that modified peptides are kept as separate entries. They are not: precursor quantities are summed for each stripped peptide sequence, and the text now says so.
 * DRAFT WORDING FOR THE OWNER (report, steps that were missing). The method text now has a sentence for every recorded step that removes or changes data: technical-replicate imputation, duplicate removal, the protein replicate filter, the sample-correlation filter, samples removed at normalisation and, for lipids and metabolites, the intensity filter and duplicate rows.
 * DRAFT WORDING FOR THE OWNER (report, settings that were not recorded). A setting that was not recorded (normalisation method, model formula, significance threshold, trended and robust settings, internal-standard method, log transformation) is now said to be not recorded; a default was printed as the project's own. Also: the volcano sentence names the fold-change threshold that was tested; the FASTA sentence no longer says identifications were validated against the database; the STRING section states a version and method only when the record holds a STRING query; no accession cleanup is claimed without a result; the RNA report states RUVs and TMM only when recorded; the RNA, lipidomics and metabolomics reports no longer name "Your_fancy_self" as author; no figure caption is printed without its figure.
 * `study_parameters.txt` of a DIA project now holds the "Protein Accession Cleanup" lines also when the cleanup ran in the background worker. The analysis record now holds the outcome of protein accession cleanup and the number of imputed values.
 * DRAFT WORDING FOR THE OWNER (report, enrichment files). The lipidomics and metabolomics reports no longer print "Key findings" over an empty list, or a method, database and cutoff, for enrichment files that MultiScholaR did not make; they list the saved result tables, if any. The DIA with limpa STRING section names the result files that are in the publication folder instead of a file name and settings that were not recorded.
 * DRAFT WORDING FOR THE OWNER (report, enrichment findings). The DIA with limpa report printed the same three invented Gene Ontology findings for every data set (cellular stress response, cell adhesion, mitochondria and so on) whenever an enrichment file was present; the DIA-NN, LFQ and TMT reports printed three empty headings there. All four now list the significant terms of this analysis's saved result tables, per comparison and direction (at most 10 per list, with how many there are), or say that no term is listed and why: no result table was saved (the saved results do not say why), the workbook could not be saved, or a table could not be read; a run that found nothing now reads differently from no run. The name of the supplementary file is corrected to Pathway_enrichment_results_proteomics.xlsx. A project that already holds a copy of one of these templates with the old text gets the current template at the next report; the earlier file is kept beside it under another name, and the page says so. Reports made before this change with the DIA with limpa template should have that paragraph removed. No results, tables or figures change.
 * DRAFT WORDING FOR THE OWNER (export, summary and copy buttons). Proteomics: 'Export S4 compatibility RDS' now works on every computer; before, it always failed outside the developers' test setup, on Windows, Linux and macOS alike. It needs the correlation filter applied or skipped first, and a failed download says why on the page. 'Copy to Publication Directory' names on the page every file it could not copy (before, proteomics said that all files were copied), no longer counts a heat map that was never saved as a failure, and says so plainly instead (all analysis types). Before a differential analysis, the copy and the report now say that they hold no differential results. 'Generate Report' after a copy that stopped now says why nothing was made. A settings file that 'Save Workflow Arguments' cannot write, for example because another program has it open, is named on the page. Buttons pressed too early or out of order now name the step that is needed: an export after a new normalisation run and before the correlation filter, loading a session file that cannot be read, and 'Download All Results' before the differential analysis. On a finished proteomics analysis, 'Copy to Publication Directory' and then 'Generate Report' no longer need 'Export Filtered Data Session' to have been pressed: the copy makes the session file itself, never copies one that is older than the current table, and names it on the page if it cannot be made; a session file that cannot be written then stops neither the copy nor the differential analysis. A copy that stops also means that the report asks for a new copy. 'Export Filtered Data Session' says in which folder the session file is and how to reopen it, and the note after 'Save Workflow Arguments' about a session file that was not updated points to 'Copy to Publication Directory'. In lipidomics and metabolomics a heat map saved with 'Save Heatmap' is named as not included. A session file now opens in its own project also after 'Save Workflow Arguments', 'Copy to Publication Directory' or a report have written the settings file again (the project's own, newer file is kept). A report made without 'Save Workflow Arguments' now uses the settings and the record of the current analysis: proteomics no longer says that the use of RUV is not recorded, and lipidomics and metabolomics no longer produce a report with 'Error running Main function' in it; a report that holds such an error is no longer called a success. A copy that could not write a file now says that the copy is incomplete and names each file and its folder, including a results workbook that another program holds open. On a proteomics project started with 'Import Existing Design', a session file still cannot be made; the export now says so and no longer blocks the differential analysis afterwards. All analysis types: an analysis added after the first copy can be copied and reported, and a second project opened in the same R session no longer copies from the first project's folders. No numbers change.
 * DRAFT WORDING FOR THE OWNER (export, summary and copy buttons). Proteomics: 'Export S4 compatibility RDS' now works on every computer; before, it always failed outside the developers' test setup, on Windows, Linux and macOS alike. It needs the correlation filter applied or skipped first, and a failed download says why on the page. 'Copy to Publication Directory' names on the page every file it could not copy (before, proteomics said that all files were copied), no longer counts a heat map that was never saved as a failure, and says so plainly instead (all analysis types). Before a differential analysis, the copy and the report now say that they hold no differential results. 'Generate Report' after a copy that stopped now says why nothing was made. A settings file that 'Save Workflow Arguments' cannot write, for example because another program has it open, is named on the page. Buttons pressed too early or out of order now name the step that is needed: an export after a new normalisation run and before the correlation filter, loading a session file that cannot be read, and 'Download All Results' before the differential analysis. On a finished proteomics analysis, 'Copy to Publication Directory' and then 'Generate Report' no longer need 'Export Filtered Data Session' to have been pressed: the copy makes the session file itself, never copies one that is older than the current table, and names it on the page if it cannot be made; a session file that cannot be written then stops neither the copy nor the differential analysis. A copy that stops also means that the report asks for a new copy. 'Export Filtered Data Session' says in which folder the session file is and how to reopen it, and the note after 'Save Workflow Arguments' about a session file that was not updated points to 'Copy to Publication Directory'. In lipidomics and metabolomics a heat map saved with 'Save Heatmap' is named as not included. A session file now opens in its own project also after 'Save Workflow Arguments', 'Copy to Publication Directory' or a report have written the settings file again (the project's own, newer file is kept). A report made without 'Save Workflow Arguments' now uses the settings and the record of the current analysis: proteomics no longer says that the use of RUV is not recorded, and lipidomics and metabolomics no longer produce a report with 'Error running Main function' in it; a report that holds such an error is no longer called a success. A copy that could not write a file now says that the copy is incomplete and names each file and its folder, including a results workbook that another program holds open. All analysis types: an analysis added after the first copy can be copied and reported, and a second project opened in the same R session no longer copies from the first project's folders. No numbers change.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics and transcriptomics import: a file that cannot be read no longer leaves the earlier table loaded. Nothing is imported from it and a box that stays says so (before, the earlier data could be imported under the new file's name).
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Transcriptomics import: a count table without a gene-name column keeps every sample (before, the first sample was taken as the gene name); the gene IDs are used as names, and the page says that no gene name column was found. The gene-name column is proposed from the usual names (GeneName, gene_name, symbol, gene_symbol, genesymbol, external_gene_name, hgnc_symbol), else from the first text column that is not a position or biotype column, so a featureCounts table (Geneid, Chr, Start, End, Strand, Length, samples) reads without a red box; "(None)" can always be chosen, and the sample count on the page is the number of samples imported.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics: a chosen second file is never left out. It is named after its file when no name is typed, can be removed again, and a second file without a name or that cannot be read stops the import.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics, transcriptomics import: the columns that will be imported as samples are listed and can be unticked. Columns known by their names not to be samples (annotation, gene identifiers, positions, row numbers, and group columns of MS-DIAL, XCMS and Compound Discoverer where their headings show it) are no longer counted as samples; number columns left out this way are listed unticked, so one that is a sample can be ticked. Group columns that cannot be told from samples by their headings must still be unticked, as the page says for XCMS, Progenesis QI and Compound Discoverer files.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics, transcriptomics import: decimal commas are read as decimals (before, 174029,1 could be read as 1740291). A file that uses both a point and a comma as the decimal mark, or has a mark that could separate thousands (1.100,5, or 1,234 with nothing else to settle it), is refused with the column and the value. Where a file holds commas that look like thousands marks (1,234,567 or 1,234.5) they are read so, also in the columns written as 1,234; the check says so for each such column and asks you to confirm, because a list such as 184,104,125 looks the same. The table is not imported when only columns that are not ticked as samples showed how a mark is to be read.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics, transcriptomics import: where a number such as 1,234 or 1.100 is read as a decimal and could also be a thousand, the check lists a column and an example to confirm. Columns whose thousands are separated by a space or an apostrophe are named instead of silently left out.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics, transcriptomics import: "Process Imported Data" is off until a file has been read (before, it could be pressed and nothing happened); with no ID column chosen it says so; an entirely empty gene-name column is no longer said to hold numbers.
 * DRAFT WORDING FOR THE OWNER (UX audit). Buttons and boxes that should be off when a page is first opened are now off (before, they were on): "Undo last step" on the proteomics QC tabs, "Run" on the proteomics differential analysis tab, and "factor" and "top N" on the integration co-regulation tab. With the Custom format and an empty ID column box, Process says "Type or choose the ID column first."
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Transcriptomics import: gene IDs that are the numbers 1 to n are no longer taken for row numbers (the first sample became the gene ID). Semicolon files with points between thousands (1.000) are refused, not read as 1.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Transcriptomics import: a first column X, No or n that numbers the rows beside a gene-ID column is listed unticked.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics, transcriptomics import: the page says "Reading the file ..." while it reads; in a semicolon file, a left-out column kept as text is named with the reason.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics, transcriptomics import: a PubChem column is not counted as a sample. A file whose chosen column was deleted or moved on disk says so at Process, and a file with no ticked sample says the same thing on the check and at Process.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics, transcriptomics import: Excel, Parquet, other binary and empty files are refused with a sentence; some of them ended the session before. Text files in Latin-1 (accented letters, a µ in a column name) are read; before, such a file could end the session and lose the unsaved analysis. Proteomics import: a file whose column names are not UTF-8 is refused with that reason, also at Process when only a cell is affected and for every file of a zip; this includes a MaxQuant proteinGroups.txt, which was read before. Names with Windows-1252 letters (dashes, curly quotes) are read as written; a file that mixes UTF-8 and other bytes is refused.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics: an MS-DIAL alignment table can be imported as MS-DIAL writes it (the rows above the column names and the average and standard-deviation columns are left out).
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics: files separated by semicolons (with a decimal comma) and LipidSearch .tab files are read as tables, not as one column.
 * DRAFT WORDING FOR THE OWNER (UX audit, import of lipids, metabolites and RNA counts). Lipidomics, metabolomics: the check card is red, naming the samples, when two files do not have the same sample names; before it passed and the import then refused. The "Import Complete" box names its files and says when a newer choice has not been imported.
 * Proteomics differential analysis: when a sample name held no digit (for example "plain"), the results table and the files made from it left that sample out and put other samples' values under the wrong names. The per-sample columns are now those of the samples in the design, each named for the sample its values came from. When no sample name held a digit, the differential analysis failed outright. Fold changes, p-values and q-values were not affected. If any of your sample names has no digit, run the differential analysis again before using the per-sample values from an earlier results file.
 * DRAFT WORDING FOR THE OWNER (enrichment p-values). Proteomics enrichment tables: p-values show three significant figures, in scientific notation below 0.001 (before, 0.0000); the g:Profiler table on the page no longer repeats four columns and says that its p-values are adjusted. Saved and downloaded tables are unchanged.
 * DRAFT WORDING FOR THE OWNER (enrichment settings). Proteomics enrichment: the status gives the cutoffs as entered (0.585, not 0.6) and, with g:Profiler, the correction used, which the downloaded summary now holds too. The clusterProfiler notice about the g:Profiler correction appears only when you changed it.
 * DRAFT WORDING FOR THE OWNER (enrichment notices and connection). Proteomics enrichment: a new run takes away the notices of the run before; success notices leave by themselves and failures stay until the next run. The count of gene names taken from the FASTA file is now a line in the status box, not a notice, and is not mentioned when it is zero. When g:Profiler cannot be reached, the run stops at the first list without an answer and the status box keeps what happened and what to do; a list that was answered with no terms is not asked again.
 * DRAFT WORDING FOR THE OWNER (enrichment, unused tab). Proteomics enrichment: the tab of the method the run did not use no longer shows the other method's plot; it shows only the sentence saying which tab holds the results.
 * DRAFT WORDING FOR THE OWNER (enrichment, significant terms). Proteomics enrichment with clusterProfiler: the status, the summary box and the downloaded summary now give, for each list, how many of the tested terms are significant (for example 82 of 808), and the table on the page and in the zip has a Significant column. Before, every term with a listed protein was counted as a result, so a list with nothing significant looked like a success. The saved tables are unchanged.
 * DRAFT WORDING FOR THE OWNER (enrichment, files of earlier runs). Proteomics enrichment: when a run is saved, result files of earlier runs, for this project's current comparisons, that it did not write again are moved from the pathway_enrichment folder into a dated folder under pathway_enrichment_earlier_runs. Nothing is deleted and other files stay where they are.
 * DRAFT WORDING FOR THE OWNER (enrichment, organism box). Proteomics enrichment: editing the organism box after a run no longer changes the organism, taxonomy number or method that the status and the downloaded summary give for the finished result; with an empty box the zip holds the results again. The page says to press Run Enrichment Analysis to use the new organism.
 * DRAFT WORDING FOR THE OWNER (enrichment plots). Enrichment plots: dots are spread sideways only, so each stands at the height of its own p-value. Before, they were also moved up and down at random and a term could appear on the wrong side of the cutoff line. Tables and counts were right.
 * DRAFT WORDING FOR THE OWNER (enrichment, negative cutoff). Proteomics enrichment: a fold-change cutoff typed with a minus sign is refused, under its box and at the run, and the sign is never changed for you. Before, -1 in the down box put proteins that had gone up by less than two-fold into the down list. To check an earlier analysis, look for down_log2fc_cutoff or up_log2fc_cutoff below 0 in study_parameters.txt.
 * DRAFT WORDING FOR THE OWNER (enrichment, replay). Replaying a record of an enrichment run that was made with a negative cutoff gives the same lists and tables as before, and says that the earlier rule was used.
 * DRAFT WORDING FOR THE OWNER (enrichment, small repairs). A clusterProfiler run with nothing to test no longer shows a gprofiler2 count; the g:Profiler table shows the term name without scrolling; the clusterProfiler ratio columns are shown with three significant figures. Saved and downloaded tables are unchanged.
 * DRAFT WORDING FOR THE OWNER (enrichment, reopened project). A reopened project says where the result tables of the earlier run are, and a download made before any run no longer says that the analysis may have failed.
 * DRAFT WORDING FOR THE OWNER (enrichment, audit corrections). Under the q-value rule "X of N terms significant" gives the number of terms in the saved table. A download after a run that was not saved is refused. Only files of the app for this project's comparisons are moved. A g:Profiler reply without a result is asked again, and its failure is no longer put down to your connection. An empty cutoff box, a list without terms and very large cutoffs are described in plain words.
 * DRAFT WORDING FOR THE OWNER (enrichment, table buttons). The buttons of the enrichment tables are named for the page they save ("Copy this page", "CSV (this page)", "Excel (this page)"), and the page says that the download for the comparison has every row.
 * DRAFT WORDING FOR THE OWNER (enrichment, Run without a differential analysis). Proteomics enrichment: without a differential analysis 'Run Enrichment Analysis' is off and the page says what to do ('Run DA Analysis' when the normalised data are at hand, after the correlation filter and the RUV-III covariates if those are still missing; 'Load Filtered Session', with what it brings back, when the project saved them); a download made before a run says the same next step. Before, the button did nothing and said nothing.
 * DRAFT WORDING FOR THE OWNER (enrichment, g:Profiler counts and download name). Proteomics enrichment: a g:Profiler run no longer reports "clusterProfileR: 0 terms", on the page or in the downloaded summary, and a download made before any differential analysis is named "Enrichment_results_no_run_<date>.zip" (before, "Enrichment_results__<date>.zip").

 * Proteomics differential analysis: when a sample name held no digit (for example "plain"), the results table and the files made from it left that sample out and put other samples' values under the wrong names. The per-sample columns are now those of the samples in the design, each named for the sample its values came from. Fold changes, p-values and q-values were not affected. If any of your sample names has no digit, run the differential analysis again before using the per-sample values from an earlier results file.

 * Lipidomics and metabolomics: results saved by an earlier version with feature identifiers that are all digits (for example MS-DIAL numbers) are replayed with the same values as before, and normalising such a project again writes the identifiers as they are (100000, not 1e+05). Proteomics projects with numbers as identifiers can be normalised again and analysed, with the values before normalisation in the results. Because identifiers are now read as text, a strict replay of a project with numeric identifier or annotation columns lists differences in those columns; the values are identical.

 * Differential analysis: after a saved state with no sample left, Run says that the correlation filter removed all samples; the proteomics status says why Run is not available, also beside finished results; an assay with no result for a comparison is said so in place of the interactive volcano; a lipid session whose assays do not match is refused before anything in the open project changes; and a press before the correlation filter is applied or skipped names that step, and the message stays until it is closed. In proteomics, a correlation filter that removed every sample is now recognised, and after an Undo a press says that the Normalization tab has to be finished. In lipidomics and metabolomics, one remaining group or a comparison whose group has no sample is said in plain words with the group names.

 * Saved PDF figures keep Greek and other letters that R's standard PDF device wrote as dots (for example "α-tocopherol"), in proteomics, lipidomics, metabolomics, transcriptomics and integration. Where R has Cairo graphics, ordinary letters in these PDFs are now set in the system's sans-serif font instead of Helvetica; size and layout are unchanged.

 * When no sample is left (for example after a correlation filter that removed all of them), pressing Run says so and what to do; in lipidomics and metabolomics it ended the app session.

 * Numeric identifiers such as 100000 are no longer written as 1e+05. Unequal group sizes no longer lose the before-normalisation columns. The status line says what Run would refuse instead of "Ready".

 * RNA-seq: when no unwanted variation was removed, the figures, their titles and the log no longer name RUV.

 * Lipidomics, metabolomics and transcriptomics: a numeric identifier column no longer stops differential analysis; identifiers are read as labels.

 * Loading a saved differential-analysis session asks first when results are open, and no longer ends the session on a finished analysis.

 * Lipidomics and metabolomics: the heat map and interactive volcano work when the normalisation method is None.

 * Lipidomics and metabolomics: a feature without a value no longer removes the interactive volcano; the page says how many are not shown.

 * Results tables: the buttons say that they copy or save the page on screen, and a table cut by Max Rows says how many rows there are.

 * Where Storey's q-value could not be calculated, the page and the saved results say that the q-value column repeats the Benjamini-Hochberg values.

 * Differential analysis: the help text under the choice of test follows the test chosen.

 * Differential analysis: the status line says which comparisons will be tested, or what is still missing.

 * Lipidomics and metabolomics: the heat map legend names the scale that was drawn.

 * Lipidomics and metabolomics: where nothing passes the threshold, the page says so in plain words and how to see every row.

 * Lipidomics and metabolomics: plot labels tell features apart, and a lipid class column is headed as a class.

 * Proteomics results files: the columns that were named raw. are now log2_before_normalisation. and hold the values after quality control and before normalisation; where those are not available the columns are left out and the app says why. Statistics are unchanged.

 * Result figures have a description for screen readers; a volcano plot's description gives the counts it shows.

 * While another step is running, the differential analysis page says so and its Run button waits; a refused press stays on screen. It can no longer run before the correlation filter has been applied or skipped.

 * "Load Filtered Session" now asks before loading saved data that another project wrote, naming that project and the date; where an older file records no project and is not in the open project's folder, it says so. Saved proteomics sessions now record the project that wrote them.
 * Lipidomics, metabolomics and proteomics: a sample correlation threshold that would remove every sample is now refused. Nothing changes, and the page gives the threshold asked, the number of samples and the highest correlation found.
 * Lipidomics and metabolomics: the internal-standard figures of quality control show the standards a run would use (the pattern in the annotation column, or the ID column when there is none), and say so when there are none. Before, they searched the ID column and could use built-in name patterns. No figure file is saved then. No table changes.
 * Lipidomics and metabolomics, changes results where affected: the file for combining omics now finds internal standards by one rule, the annotation column, or the ID column when there is no annotation column. With an annotation column, a feature whose ID matches the pattern but whose annotation does not is no longer marked and stays in the integration. The file marks what the run used: when standards were ticked by hand, only those; else the rows named by a table's internal-standard flag column; else the pattern. With ticks in one assay only, rows matching the pattern in the other assay now enter the integration as ordinary features.
 * Lipidomics and metabolomics, changes results where affected: with internal-standard normalisation, a feature with a blank annotation cell is no longer dropped from the data.
 * Lipidomics and metabolomics: a refused correlation threshold is reported in one message, not two.
 * DIA: "Run Normalization & RUV" on a peptide table says what is missing and which steps to apply, in place of an internal error.
 * DIA: the undo and result texts name the steps as the Quality Control tabs do (Protein Evidence, Intensity Filter, Sample Quality, Replicate Filter, Imputation, Log2 Matrix).
 * Lipidomics and metabolomics: the processing history names the normalisation steps in plain words.
 * The text of the button that skips the correlation filter wraps inside the button.
 * DIA: after a precursor rollup made without the Q-value filter, Protein Evidence says that it cannot run and what to do, in place of ending in an error.
 * Lipidomics and metabolomics: the page names the internal standards used in each assay and says when samples were scaled to a single one.
 * RUV approaches: no advice to choose is shown on an approach that cannot be chosen; clearer advice words; the closed section also names the approach of the last run.
 * Smaller repairs: the processing history follows later steps; a normalised table is not asked about before "Finalize QC" refuses it; after Skip the figure says that all samples were kept; corrected help texts; points in box plots are spread so that many samples can be told apart; long figure captions are wrapped.
 * All omics: a number typed beside a threshold slider is the value used, also when the button is clicked at once or Enter is pressed. Before, the previous value could be used.
 * Lipidomics and metabolomics: the Internal Standards tab gives one CV per standard, also when standards share an annotation; before, they were merged into one.
 * Lipidomics and metabolomics reports: the number of internal standards used per assay is now shown.
 * Metabolomics and lipidomics: after the correlation filter had removed samples and normalisation was run again, applying the same filter again was refused with an untrue reason. It is now applied.
 * Lipidomics and metabolomics, changes results where affected: internal standards are searched in the annotation column, or in the ID column when there is no annotation column, by the same rule everywhere. The page, the analysis record and the report say how many standards were found in each assay and that internal-standard normalisation was not applied where none was found. With the method None and no standard found, the app asks before running.
 * RUV approaches: the 'Tier' column is now 'Advice', with a word in every row, and the section says to keep the default if you are not sure.
 * All omics: the end of quality control and the report name every step that was not applied; finishing with no filter applied, or going on without the 1 % limit on DIA, asks first.
 * DIA and DIA with limpa: the Q-value filter can be applied after later steps. It is applied to the imported table, the steps done since the import leave the analysis, and the result names them so that you can apply them again.
 * Lipidomics and metabolomics, script use of resolveDuplicateFeatures(), changes results for tables without an annotation column, and for annotated tables when itsd_pattern_columns is the ID column: internal standards are now found by their ID there, so they are kept apart. They keep their ID; only repeated IDs are numbered _1, _2, skipping numbers in use. A pattern matched at the start of an ID still finds numbered ones; with a pattern tied to the end of the ID (such as _d[0-9]+$) they are no longer found, and a warning names them.
 * Lipidomics, metabolomics and transcriptomics: the closed RUV section no longer shows a space before the full stop.
 * Quality control: the tabs of the steps that are done are marked, and a skipped imputation is named among the steps not applied, on the page and in the report.
 * PCA figures of metabolites, lipids and proteins say what scale their values have; the sample-correlation histogram of metabolites and lipids starts its axis at the lowest correlation and states it.
 * Lipidomics and metabolomics: with no internal-standard pattern from the import and ITSD ticked, the run no longer stops with an error; internal-standard normalisation is not applied and the page says why.
 * All omics: emptying the row-limit box above the results table no longer puts an error in place of the table.
 * All omics: the quality-control tabs say which steps are done and what each filter will do with your design.
 * RUV plots no longer mark a best percentage where none was chosen, and a RUV approach that is not available keeps your earlier choice.
 * Pages with nothing to show say why, in place of blank plots or lines meant for another step.
 * The correlation filter and normalisation pages say in plain words what each button does and what to do next.
 * Sliders have a box to type the exact number.
 * Metabolomics and lipidomics: the quality-control sample check says when no sample can be flagged; transcriptomics before-and-after plots share their axes.
 * PCA plots say what share of the variance each axis holds and how many features they are drawn from; box plots no longer have notches and show every sample.
 * Texts and controls of another analysis route are no longer shown: DIA checkpoint and DIA-NN choices, limpa and imputation sentences, and 'lipid IDs' on RNA data.

 * Proteomics: a project saved from the Summary tab after the model formula was changed reopens with the formula last analysed or saved, also for files already saved that way.
 * Differential analysis: a column name with a space no longer replaces the degrees of freedom with a parse error; `cut(age, 2)` or `I(age > 40)` is described as categories, and `age + log2(age)` names both uses. The transcriptomics page names unused configuration columns before normalisation too.
 * Proteomics: a saved session also opens after another analysis run, a Summary save or a design save that changed only the formula. It is refused, saying to export again, when the data, the quality control settings, the design or the comparisons changed.
 * Proteomics: a saved session opens without its old results, and says so, when the project's analysis was run after the session was saved; run it again before copying the results or generating the report.
 * Proteomics: a session saved by an earlier version opens when the project still holds its design (or holds none), and says what it cannot check. Where the project's design differs (sample names, groups or another column) it is not opened and nothing in the project is changed; it can be loaded into a new, empty project. Differing comparisons are replaced by the session's, the earlier list kept.
 * Proteomics: a session loaded into a project without a design file now writes its design and comparisons there, so the report and the copied results can be made.
 * Differential analysis: results made by an earlier version with numbered replicates (or donors, batches) used as a measurement now say so on the analysis page and in the report and record; a new run treats those numbers as labels, so p-values can change.
 * A design save no longer damages list settings in `config.ini`; saving an imported design folder again with nothing changed leaves its data table as it is.
 * Design folder: a save cut short by a full disk or by closing the app no longer leaves a mixed or truncated set.
 * Design import: a folder saved from another kind of data (for example an RNA folder into a lipidomics project) is refused, naming both, before anything in the project changes. An older folder that records none is imported, and the app says what it could not check.
 * Design import: for a folder without `column_mapping.json` the app shows which columns it took from the tables, and refuses the folder when it finds no sample columns or no identifier column.
 * Design import: a file that cannot be read, or tables that do not fit the design, are refused in plain words that name the file. R's own message goes to the log.
 * Proteomics: Load Filtered Session restores the model formula in force when the session was saved, not one the data still holds from the first design save, and says so when the two differ.
 * Proteomics: a saved session opens again after a differential analysis was run. A run with an unchanged formula no longer rewrites `config.ini`, and a changed formula line there no longer counts as a conflict.
 * Transcriptomics: the analysis page describes the model that is fitted, and names columns of an imported formula that it does not use.
 * A reopened lipidomics or metabolomics session says before Run how number columns are used. A column inside a function such as `log2(age)` is described by what the model makes of it. `batch` and `replicate` columns, plurals and number endings are taken as labels. The page separates what the next run will do from what the last run did.
 * Differential analysis: a design column named for a donor, patient, subject, participant, individual, animal, mouse, pair, block, batch or replicate is read as labels, also when it holds numbers. Numbering replicates, donors or pairs works as labels only when the same number is the same donor or block in every group. The analysis page says before Run how each column of numbers will be used.
 * Differential analysis: a comparison is judged on the model that is fitted, with the unwanted-variation factors, and on the samples each assay has; when the factors are too many, they are named as the cause. The reason stays on the analysis page until the next run, and the lipidomics and metabolomics reports list a refused comparison once. `runTestsContrasts()` warns when a script asks for a comparison the model cannot estimate (its values are unchanged).
 * Saving or importing a design with a model formula that cannot be read, or that names a column the design does not have, is refused with the reason, also when only the formula changed.
 * Importing a design folder into a project that already has a saved design now replaces the whole set of design files (design, comparisons, data tables, column mapping), so the project's folder never holds new groups with old values. The earlier set is kept in an `earlier_design_<date>` folder. If a file cannot be written, the earlier files stay as they were and the app says so. If you imported a corrected folder with v0.9.0 to v0.9.2 and later opened that project's folder again, compare its `design_matrix.tab` with its data tables.
 * Other comparisons imported with the same design and data now replace the project's comparisons file, and a design saved with no comparison no longer leaves the earlier file behind.
 * Lipidomics and metabolomics: "Load Filtered Session" now brings back the model formula the session was saved with, not the one from the first design save.
 * Replaying an older analysis record names each sample with no value in a design column once, and no longer says that a transcriptomics batch was read as numbers.
 * Proteomics: a new project that opens a saved design folder (DIA, DIA with limpa, LFQ, TMT) now shows the folder's samples, groups, factors and comparisons on the Design page, which was empty before. You can edit and save the design there again. Results, saved tables and files are the same as before.
 * DRAFT WORDING FOR THE OWNER (UX review, reopened sessions). When a saved session and the project's config.ini hold different model formulas, the app no longer decides by the files' dates (they change when a project is copied, unzipped or synchronised). It takes the formula recorded as saved later (config.ini now records when its formula was saved); when nothing recorded decides, it shows both formulas and you choose.
 * DRAFT WORDING FOR THE OWNER (UX review, replay). An analysis record made before batch, group and factor columns were read as labels replays with its own numbers (the column enters the model as a number, as when it was recorded), and the replay says so. A new run records the label rule.
 * DRAFT WORDING FOR THE OWNER (UX review). A sample with no value in a design column that the model formula uses (for example an empty batch) was left out of the differential analysis without a word. The analysis now stops before fitting and names the samples and the column (proteomics, including DIA with limpa, lipidomics, metabolomics, transcriptomics). Results of an earlier project where this happened used fewer samples than the design lists.
 * DRAFT WORDING FOR THE OWNER (UX review). The proteomics Design page no longer stops when an imported design has a numeric batch column and the data has a Batch column.
 * DRAFT WORDING FOR THE OWNER (UX review C-new-5). A proteomics project started with "Import Existing Design" can now make a session file ("Export Filtered Data Session"), which loads again. All four design imports now also leave design_matrix.tab and contrast_strings.tab in the project, so the report of such a project no longer says "Design matrix file not found" and holds its sentence on the model tested (lipidomics and metabolomics too).
 * DRAFT WORDING FOR THE OWNER (UX review G2-13). A saved lipidomics or metabolomics design folder with no annotation column, or no internal-standard pattern, now opens with "Import Existing Design" (it stopped with "Error during import: missing value where TRUE/FALSE needed"). A folder that cannot be read whole now leaves the page as it was.
 * DRAFT WORDING FOR THE OWNER. The analysis page no longer puts an older model formula back: after a new normalisation or a change of tab it holds the formula saved, imported or run last, and one typed there is kept. On lipidomics and metabolomics the formula saved last is used also when a formula-only save is followed by a changed design.
 * DRAFT WORDING FOR THE OWNER. Batch names such as `2024-01-05`, `plate-1` or `day 1`, and interaction terms in the formula, no longer stop the differential analysis with an R error. An empty formula, a formula naming a column the design has not, and an incomplete formula are refused when the design is saved, with a sentence saying why; so is a comparison of a group whose name holds a space or a symbol such as `-`.
 * DRAFT WORDING FOR THE OWNER. Replicate numbers in a model formula are now labels, as batch numbers are, so `~ 0 + group + replicates` with replicates numbered 1 to 3 in every group is the paired (blocked) design; before, the number was fitted as a straight line. A formula that does not name `replicates` gives the same results as before. The batch, group, factor, technical-replicate and replicate columns are always labels; any other column is used as written (a column of numbers is a number), and the Design page, the analysis page and the report now say which for each column of numbers in the formula. Earlier results affected (v0.9.0 to v0.9.2): only analyses whose formula named `replicates`. An affected analysis must be run again.
 * DRAFT WORDING FOR THE OWNER. A comparison that the chosen model cannot estimate is now refused, with the comparison and the reason (for example: "KO and WT were never measured in the same batch, so their difference cannot be separated from the batch"), on the analysis page, in the analysis record and in the report; the other comparisons of the run are tested. When a model column repeats what the others hold, a notice says it was left out. Proteomics, lipidomics and metabolomics. A comparison that the design can estimate but one feature, with missing values, cannot is handled as before. Earlier results affected (v0.9.0 to v0.9.2): an analysis whose formula had a term that could not be separated from the groups of a comparison (most often a batch that holds only one of them). Such a comparison was given fold changes and p-values that mix the group with that term; do not use them. To check an old project, look in `design_matrix.tab` whether the groups of each comparison share batches (or levels of the other terms of the formula).
 * DRAFT WORDING FOR THE OWNER. An analysis record made before these two rules (replicate numbers as labels; comparisons that cannot be estimated are refused) replays with its old numbers and says that the earlier rule was used.
 * DRAFT WORDING FOR THE OWNER. After an imported design, the project's `contrast_strings.tab` holds the imported comparisons and no others: an earlier design's file is removed when the imported one has none.
 * The differential analysis fits the model you asked for (proteomics, lipidomics, metabolomics). Two faults are repaired. (1) The model formula typed or saved on the Design page was not used: lipidomics and metabolomics analyses started with `~ 0 + group` whatever the design said, and so did proteomics after a saved design folder was opened in a new project. (2) After a saved or imported design was opened, batches numbered 1, 2, 3 (and dates) were read as measured numbers, so the model fitted one straight line across them instead of one level per batch. Batch, group, factor and technical-replicate-group columns are now read as text, as typed ("01" stays "01"); other columns of a design file (for example an age) stay numbers. A formula edited on the analysis page is now also written to `config.ini` and shown on the Design page.
   * Earlier results that can differ (v0.9.0 to v0.9.2): lipidomics and metabolomics analyses of a design whose formula was not `~ 0 + group`; proteomics analyses of a design folder opened in a new project; any analysis with batch in the formula run from a saved or imported design whose batches are numbers or dates: three or more, or two when some values are missing or on DIA with limpa (where the values carry weights). The same holds for a factor column of numbers (for example a dose) named in the formula: it now enters as labels, one level per value.
   * To check an old project: compare the formula in `analysis_record.json` (the one fitted) with `formula_string` in the design folder's `config.ini` (the one saved). For batches and factors, look in `design_matrix.tab` for a `batch` or factor column of numbers or dates that is named in the formula of an analysis started from a saved or imported design. An affected analysis must be run again.
 * Lipidomics and metabolomics: a saved design folder made from data without an annotation column can be imported again. Before, the import stopped with "missing value where TRUE/FALSE needed". A folder whose column mapping names no ID column is refused with a message that says so.
 * Proteomics: a changed FASTA brought in with the project's own design now empties only the pages of the steps it sets aside (from Accession Cleanup on); the earlier Quality Control pages keep their settings and figures.
 * Proteomics: after a later import that was refused or cancelled, the design builder shows the kept design again and the Differential abundance page its results. A project file whose safety copy could not be made is left as it is instead of being deleted.
 * A refused import into a project that already holds one now keeps every field and result and says so; Save Design no longer drops sections of the project's config.ini.
 * In lipidomics, metabolomics and RNA import, an unreadable file no longer leaves the previously chosen file to be imported in its place; Import now says that the file could not be read.

 * Saving a changed design, or importing another project's saved folder, clears the figures, results, report and Setup summary made before. After a new file or an Undo the normalisation figures, candidate tables and RUV results of the earlier table are not shown until they are made again.

 * An Undo removes the omic's earlier integration input, and the recorded settings of the undone proteomics steps. The notice after every step was undone also says what to press in a reopened project, and on DIA with limpa names "Compute RUV-III Covariates".

 * A project saved with a normalised table that had been made from a table since undone in Quality Control now sets that table and its results aside when it is opened, and says what to press; "Run Normalization & RUV" no longer takes an undone table.

 * After an Undo, or after importing a new file, the figures, result texts, saved and copied marks and enrichment results of the steps that no longer hold are cleared. Lipidomics, metabolomics and transcriptomics have "Undo last step" under the processing history on Finalize QC, and the refusals name that tab, the button and the step as the history shows it.

 * Importing another project's saved design folder now asks first, naming the folder. DIA with limpa keeps the next step under "Run Normalization & RUV". Two messages that were not true after an Undo or a redone Quality Control now say what happened and what to press.

 * Importing a second file after the design was saved now asks first, then starts the analysis again (design, quality control, normalisation and differential analysis are removed from the app; saved files stay, but the import and later steps replace files of the same name). A file that cannot be read leaves the open analysis as it was.

 * Lipidomics, metabolomics and transcriptomics: "Revert" on Quality Control asks first, names the step, stops at the saved design and is off when there is nothing to undo.

 * After an undo the step bar marks the later steps as to do and names the results that no longer match. The processing history follows every step and names it in plain words. On DIA with limpa, Normalisation is ticked only after the RUV-III step. A quality-control step that is already applied gives a notice, not an error, also when the app is started from R.

 * Proteomics: after an Undo no later step uses the undone table. On DIA with limpa, "Compute RUV-III Covariates" (and its Skip) now refuses when the Quality Control table has changed since normalisation, and a project that already used an undone table is repaired by pressing "Run Normalization & RUV" again. Undo stops at the table made by Save Design. Projects in which every step was undone are told how to start again.

 * DRAFT WORDING FOR THE OWNER (UX review, wrap-up of the audit findings). Text only. On DIA with limpa, after a RUV-III request that failed, choosing the no-RUV option does not end the failure by itself: the messages now say to press "Compute RUV-III Covariates" to confirm. Where no search over control proteins ran, the RUV plot and table say so instead of "Run normalization...". The label of the control search, the help above its table and the share-of-controls line are corrected for a supplied control list and for runs with no recorded share. Protein replicate filter: supplied control proteins are kept if they have any value. The "skipped" notice for between-sample normalisation says the method is None, the default for this route. The Undo question mentions a running step only while one is running: the tab's own step "is stopped"; for a step on another tab, named, it says that undoing does not stop it but that its result will not be used. Where the imported data is no longer in the session, the Undo button of the Q-value Filter tab is greyed out and says "Nothing to undo on this tab".
 * DRAFT WORDING FOR THE OWNER (UX review, import). "Overwrite Project" now says what it deletes (the folders of the ticked omics inside results, results_summary and scripts, the saved analysis included; other files are kept) and asks a second time ("Delete and start again") before it deletes anything. Once an analysis is open, unticking its tile on Home no longer removes it: the tile stays ticked and a message says so (ticking another tile after setup still rebuilds the open pages; that part is not fixed). Importing a second time with another DIA-NN workflow or file type no longer empties the existing import; the page says that a project keeps the file type and DIA-NN workflow of its first import and that to use another one you close and restart the app and start a new project with a new experiment label, and the workflow choice is locked after an import. An import that stops now leaves its reason in a red box under the Import button until the next import, an unreadable file shows the reason under the detected format, and Import is refused with a message while the format is unknown. The developer box "Capture Test Checkpoints" is shown only in test mode. The FASTA failure message lost its "DRAFT:" prefix. No result changes.
 * DRAFT WORDING FOR THE OWNER (UX review fixes A6, A7, A18, A19, A20, A38). Proteomics design builder: saving now refuses runs that have no group, naming them, as lipidomics and metabolomics already did (before, they were silently left out; owner-visible behaviour change for parity). A rename or save that would give two samples the same name, or an empty name, is refused. The help and labels describe group labels (for example KO, WT) and the "Extract by Position" rename as the code works. A design saved without comparisons says so and that the differential analysis will then compare every pair of groups. The reset confirmation says in plain words what each part resets, and pressing Reset no longer rebuilds the builder before you confirm (Cancel changes nothing; resetting one part leaves the others as they are; this also applies to lipidomics, metabolomics and transcriptomics).
 * DRAFT WORDING FOR THE OWNER (UX review 2026-12-22, quality control texts, DIA and DIA with limpa). (1) If the protein rollup drops samples because they had too few peptides, the result text now names them ("2 samples were dropped because they had too few peptides to quantify: S07, S11. They are left out of every later step."); before, only a 10-second pop-up in the unmanaged app said so. (2) The last quality control step of each route now ends with "Quality control is complete: N proteins remain. Next: open the Normalization tab." in its result text and pop-up; the DIA route said "Pipeline complete!" and the limpa route said nothing. (3) A step that is skipped (Accession Cleanup without a usable FASTA file; imputation without technical replicates; the limpa Between-Sample Normalisation with method None) now says it was skipped and why, in plain words, instead of "completed" or a code such as technical_replicate_column_not_declared. (4) Texts that misstated the rule applied are corrected, with no rule changed: the Protein Replicate Filter (keeps proteins with at least 2 values in at least 2 groups), the peptide strict intensity filter (every run at or above the intensity threshold set below), the protein minimum-replicates text (largest group; smaller groups held to the same share of missing values) and Duplicate Removal (the chosen method, not always the mean). (5) The Parallel Processing Cores box of the Protein Replicate Filter now says the step runs on one core; the number is only recorded. (6) In the dark theme the threshold and detected-value boxes and the help text are readable (contrast at least 4.5:1). (7) Before the design is saved, the proteomics Quality Control tab now says what to do instead of showing steps (and Apply buttons) that do nothing yet; before import it no longer shows another route's steps. (8) In the dark theme the "RUV-III Will Be Skipped" box on the Normalization page is readable. No result changes.
 * DRAFT WORDING FOR THE OWNER (UX review 2026-12-22, qc-revert: A1, A2, A12, A40). On every proteomics Quality Control tab, the "Revert" button now reads "Undo last step", and its label names what that tab's button undoes: "Undo last step (Sample Quality Filter)", or on the Q-value Filter tab and IQ Protein Rollup (which go back further) "Undo 4 steps (back to the imported data)"; when the tab has nothing to undo it is greyed out and says "Nothing to undo on this tab" (before, IQ Protein Rollup showed a button that did nothing and reported success). Pressing it asks first: "Undo Sample Quality Filter? The table goes back to how it was after Peptide Intensity Filter." While a step is running the question adds a sentence: for the tab's own step "A step that is still running is stopped.", and for a step on another tab, for example, "Q-value filter is still running on another tab; undoing does not stop it, but its result will not be used." When more is undone, the question counts and names every step, including Normalisation, RUV correction and the Correlation Filter. If the table changes while the question is open, the undo is not run. After an undo the tab says "Undone. The table is now at: Sample Quality Filter." (before, it printed an internal name such as "Reverted to previous state: sample_filtered"), and a failure says "The step could not be undone: ...". What is undone is unchanged: the button still undoes the most recent step whichever tab it is on. The messages that told you to "press Revert" (the refusals after normalisation and the reset refusal) now say "Undo last step". When you press Apply on a step that is already done, the message is a plain notice instead of a red error: "Peptide Intensity Filter is already done; its result is on its tab. The table is now at: Sample Quality Filter. To redo it, press "Undo last step" 2 times, then apply it and the later steps again." A step whose result the browser did not confirm within 30 seconds (for example because you were on another tab) is no longer reported as "Error applying ...": you are told "<Step> has finished and its result is saved. If its figure is not shown, open its tab; you do not need to run it again." The text read out for the Quality Control figures (their alt text) is now the step name and the first line of its result with a number, for example "Sample quality filter: Proteins remaining: 4210", instead of a 64-character code. No result, setting or number changes.
 * DRAFT WORDING FOR THE OWNER (UX review of DIA and DIA with limpa, A9, A10, A26-A33, A41, A42, A45). Differential analysis (proteomics): the warnings above the Run button about the residual degrees of freedom and about an unwanted-variation factor that follows your groups are now shown for proteomics too, as for the other omics. The status box says "[NOT READY] No data is loaded yet. Finish the Normalization tab, then come back here." before data is loaded, and the number of comparisons that will be tested ("1 comparison", "N comparisons") once it is, where it used to say "Click 'Run DA Analysis' to start" in both cases. In DIA with limpa the status also says "[NOT READY]" and names the RUV-III step, and the Run button is disabled, while the RUV-III covariates are chosen but not computed, or their computation failed; the warning about a factor that follows your groups is shown for DIA with limpa as well. In DIA with limpa the fold-change cutoff is labelled "Fold-change cutoff (marks results; not part of limpa's test):", because limpa's test is against zero change and the cutoff only filters the significant lists and colours the volcano. The results tables' Copy, CSV and Excel buttons now read "Copy this page", "CSV (this page)" and "Excel (this page)" (they save only the rows shown); "Max Rows:" is now "Rows per page:"; "Download All Results" holds the whole table. Heatmap legend: "Z-score" is now "Z-score (per protein)", "Z-score (per sample)", "Z-score (per protein, then per sample)" or "log2 intensity", following the scaling chosen. Enrichment: "Select Contrast:" is now "Comparison to display:" with the line "Every comparison is analysed when you press Run. This choice only sets which one is shown."; the finish message is "Enrichment finished for all N comparisons. Showing: X."; "Download All Results" is now "Download results for this comparison (.zip)" (it holds the comparison shown); with Direction "All" the plot shows the up and the down list side by side; the side-by-side plot has the title "Enrichment for <comparison> (up and down lists)"; the STRING tab says that STRING enrichment is not run there and that the Integration module has its own Enrichment tab for a feature list from a factor, the status no longer lists "STRING-DB: N networks", and the method box says "g:Profiler will be used for <species>. It tests GO, KEGG and Reactome terms."; the notice of out-of-date results no longer starts with "DRAFT:". The step bar opens Summary when the differential analysis is complete, marks Enrichment "(optional)" and no longer holds it as the current step once it is skipped, and marks Summary done when the report is made. A failed report in the installed application points to the log folder (Help > Open the logs folder) instead of the R console. After "Export Session State (.RDS)" the status says the file is a snapshot for your records or for support that the application does not reopen, and for proteomics, lipidomics and metabolomics names the button that writes the file that does reopen ('Export Filtered Data Session' or 'Export Normalized Data' on the Normalization tab).
 * DRAFT WORDING FOR THE OWNER (UX review 2026-12-22, proteomics Normalization tab). On DIA with limpa, after the correlation filter the text now says "Next: press 'Compute RUV-III Covariates' below to apply your RUV choice; the differential analysis needs it." instead of "Ready for differential expression analysis" while the chosen RUV step is still to do. With no RUV chosen the notice after the normalisation says that no RUV is computed and that pressing "Compute RUV-III Covariates" is optional (it only records the choice). The "FINAL STEP" label is gone from the correlation filter help on all proteomics routes, which now say that samples below the threshold are removed (not "flagged"). The button "Skip Filtering & Proceed to DE" is renamed "Skip the correlation filter (keep all samples)" on proteomics (it never changed tab). The refusal texts name the option that is on screen and where ("No removal of unwanted variation" at the top of the Normalization tab, or "Skip RUV" in the options when the design section is off). A RUV picture that is not shown says "No RUV in this run, so there is no RUV view." after a skipped or declared-none RUV, and "Appears after you press 'Compute RUV-III Covariates'." while that step is still to do. With the RUV design section on, the RUV QC tab is headed "What RUV did in this run"; its summary shows the factors and controls used, with the control search's own figures in a block labelled "The control search (it set k only under the Separation rule without your own control list; otherwise shown for reference):" (the help above its table reads "This search chose the controls or k only with the earlier-versions option, or with the Separation rule without your own control list; otherwise it is reference only."), and the summary is no longer empty on DIA with limpa under a new design. With the design section off the earlier headings and search summary stay. "Control genes" reads "Control proteins"; after a skipped RUV the boxes say so (no "NA%", no "Manual selection"), and after the normalisation with no RUV result yet they say when it appears ("No RUV result yet…"); the completion notice no longer points to the empty Post-Normalisation QC tab. The greyed method box on limpa shows the method chosen at protein QC. The proteomics Run Normalization button is disabled, with "Please wait: a step is still running...", while a background step runs. No result changes.
 * DRAFT WORDING FOR THE OWNER (tester build 3, COVID pack). Several boxes on the Quality Control and design screens showed a spinner that never stopped, because nothing filled them in. On the Protein Intensity Filter tab (DIA, label-free and TMT proteomics) the "Calculated Thresholds" box now shows the two cutoffs the filter applies, in the wording of the result text: for example "Groupwise % cutoff: 66.667% (calculated)". They are worked out from your design with the same calculation as the filter, so a smaller group is held to the largest group's allowed share of missing values, as the filter does. On the Accession Cleanup tab, "Detected Delimiters in Your Data" lists the delimiters found in the protein IDs of the current table with the number of IDs that contain each, and "Sample Protein IDs" shows up to ten example IDs. Both are filled when you open the tab and after Apply and Revert, and say "Not available yet" when there is no protein table; the delimiter field is not filled in for you. The "Information" box of the design builder (all omics) now shows the number of samples, the assigned samples, the factors, the contrasts and the time. Separately, the "Number of Proteins" figure of each protein step now shows every protein step applied so far (for example Accession Cleanup and Protein Intensity Filter), not only the latest, when the step runs on the background worker; the saved figure files of those steps (PNG and PDF) change in the same way. No protein count or filtering result changes.
 * DRAFT WORDING FOR THE OWNER (KIT-445 item 5, audit K445P-04). The proteomics Summary tab no longer says "[WARNING] Report templates will be downloaded when generating report" when your project has no copy of the report template yet. The templates ship with the app and are copied into the project when the report is made, so the tab now shows the sentence the lipidomics, metabolomics and transcriptomics tabs already show: "[WARNING] The report template is not in your project yet; it will be added when you create the report." The old sentence stays only for an installation that holds no packaged template at all. Nothing else changes.
 * In the integration record, its workbook sheets and the report, the column "Settled by" printed ticket and ledger numbers (INT-, VAL-, KIT-). It is kept, because it says why a default has its value, and renamed "Basis for the default"; each entry now says in words what was decided and when. Old, then new: "VAL-221 (decided 2026-11-25: 5 factors)" is "Decided 2026-11-25 (default kept): 5 factors" (same form for the other kept model settings and "VAL-221 (decided 2026-11-25: the default kept)" is "Decided 2026-11-25 (default kept)" for the Results settings); "INT-23 (decided 2026-11-21: ...)", "INT-2 (decided 2026-11-19: ...)", "INT-3 (...)", "INT-12 (...)", "INT-24 (...)" and "INT-15 (...)" are "Decided <same date>: ..." with the same words; "INT-010 (KIT-060 D4, decided 2026-11-17: kept as missing in that data set)" is "Decided 2026-11-17: kept as missing in that data set"; "INT-14 (several seeds, 2026-11-21); VAL-221 (decided 2026-11-25: 5 seeds, ...)" is "Decided 2026-11-21: several seeds; Decided 2026-11-25 (default kept): 5 seeds, ..."; "INT-6 (decided 2026-11-19: double), corrected by INT-17 (2026-11-21: identical on the same computer and software, not guaranteed across processors)" is "Decided 2026-11-19: double; corrected 2026-11-21: identical on the same computer and software, not guaranteed across processors"; "VAL-853 (KIT-349: a minimum-expression rule for RNA before the variance selection; DRAFT)", "VAL-855 (KIT-349: optional removal ...)", "VAL-864 (KIT-349: the leave-out check ...; DRAFT)" and "VAL-852 (KIT-349: R-squared with a permutation p replaces the analysis of variance p; DRAFT)" are "Added in this version: <same words>" (with "; DRAFT" where it was). Enrichment settings: "KIT-141 (chosen 2026-11-21 under INT-18; decided 2026-11-26, VAL-310; methods ledger, the ranked list)" is "Chosen 2026-11-21; decided 2026-11-26 (the ranked list)"; the KEGG and Reactome form is "Chosen 2026-11-21; decided 2026-11-26 (KEGG and Reactome rules)"; "KIT-141 (decided 2026-11-20 as recorded best practice; methods ledger, the STRING ranked enrichment client)" is "Decided 2026-11-20 as recorded best practice (the STRING ranked enrichment client)"; "KIT-141 (human, 9606, as the starting value; decided 2026-11-26, VAL-310)" is "Human (9606), as the starting value; decided 2026-11-26"; "VAL-51; VAL-85; KIT-183 simulation, run 45225854502" is "Project decisions, and a simulation (run 45225854502)"; "VAL-85; VAL-97; KIT-191" is "Project decisions on the permutation test"; "VAL-53; VAL-58; VAL-62; VAL-160" is "Decided after a counted simulation: off unless chosen". No default, choice or number changes. (audit K445P-17, the "Settled by" column).
 * Old, then new. Enrichment evidence table, column "Source": "KIT-183 simulation, run 45225854502, s/power.tsv" is "Simulation, run 45225854502, s/power.tsv" (likewise error-rates.tsv and familywise.tsv); the note on the power row loses "KIT-191 5.2 step 8" ("expected, not measured: BH's step-up and the permutation's floor"). Methods paragraph: "(800 simulated studies per data set; KIT-183)" is "(800 simulated studies per data set)". Replay note: "left out before the features were selected (VAL-853). The repeat applies that rule" is "left out before the features were selected. The repeat applies that rule". Differential abundance report sentence on low-intensity values: "In simulated data (KIT-211; ten settings pooled)" is "In simulated data (ten settings pooled)". Analysis record, limits: "services queried inside a worker process are not recorded (KIT-026); the list covers ..." is "services queried inside a worker process are not recorded; the list covers ...". Left as they were (not shown to users): code comments, log lines, the RUV option tables' internal source notes, and the "tar" fallback version string. (audit K445P-17, other record and report text).
 * The title of the integration Enrichment plot is no longer cut at the right edge of the saved file or of the tab: it is wrapped over several lines and starts at the left edge of the whole plot. An enrichment plot saved before this change keeps its old title until you press Save again, which writes the files again with the new title; the terms, colours, labels and ranking are unchanged. (ledger VAL-1227; Figure 6 rebuild audit D-1).
 * In a transcriptomics project with the test features on, the reference mapping made at the import step was not carried into the saved transcriptomics integration input, because the separate process that writes that input did not receive the setting that switches the mapping on; it now receives it (and the RUV design panel setting). The input now gains the mapping columns. To correct a transcriptomics input saved before this version, press Save again on the transcriptomics Summary tab. The proteomics integration input is written in the application itself and was not affected. The proteomics enrichment now starts on "Protein accessions as imported" and selects "Orthologues in the mapped reference" only once a mapping exists for the dataset; before, it started on the mapped reference and stopped with an error when there was none, and an enrichment that used to stop now runs on the imported accessions. No statistic changes. (ledger VAL-1226; KIT-443 PRE-1 audit, IA443P1-01 and -02).
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1214 (2), APP-08). The Linux installer now ships the Liberation Sans, Serif and Mono fonts (version 2.1.5, SIL Open Font License 1.1, with their licence file) and its own font configuration, on every way the application is started. Plots drawn in the app, PNG figures and PDFs written with the Cairo device (the co-regulation export and the reports) are now drawn in Liberation Sans (and Liberation Serif or Mono where a figure asks for them) on every Linux computer. Before, the font was whatever the computer's own configuration gave (Noto Sans or DejaVu Sans), and the installed application printed about 13 "Fontconfig error" lines per run when the computer's font configuration was newer than the one the application carries. Figure dimensions are unchanged; labels may take slightly different room. PDFs written with R's standard PDF device (the .pdf files saved by most figure exports) are unchanged: they name Helvetica without embedding it, and the PDF viewer shows its own font. The application's text outside figures is unchanged. The bundled fonts are the only fonts that figures can use (no fallback to the computer's fonts): Latin, Greek, Cyrillic and Hebrew letters, digits and the usual signs are covered; Chinese, Japanese, Arabic, Devanagari, emoji and check marks are not, and draw as empty boxes. The Windows installer is unchanged.
 * The integration Enrichment tab now draws a plot of the enrichment it has just run, for STRING, KEGG or Reactome, from the stored answer (no new STRING call, no key). It uses the package's enrichment bar plot (`plotEnrichmentBarplot`): each bar is -log10 of the adjusted p-value, coloured by direction (red Positive, blue Negative, black Both), with the category written beside each term. It shows at most 10 terms (ledger VAL-1219 (3)): those with an adjusted p-value below 0.05 and the smallest adjusted p-value over all categories, STRING's Publications left out. A term whose direction cannot be read is not drawn, and the tab says how many. A new "Save the table and the plot" button writes the terms table (.tsv) and the plot (.pdf and .png) to the same results folders as the Results tab (results/integration/mofa/tables and results/integration/mofa/plots). For STRING the saved table is the analysis record's form (no Publications rows, no member lists); the tab's table shows every term returned. Before, the enrichment's answer and terms were kept in the project and its analysis record, but no file was written to the results folders. (ledger VAL-1215 (3)).
 * DRAFT WORDING FOR THE OWNER (export-logging audit F-04; ledger VAL-1216). Log lines written while the app runs now show their values (file names, counts, percentages, error messages) instead of the placeholder text in braces. About 310 messages in the proteomics, peptide, lipidomics, metabolomics, report and results-summary code were affected; some of them had hidden the error text a tester needs. Only the log text changes, not any result.
 * When RUV was applied in a DIA, label-free or TMT proteomics project, and before "Save" on the Summary tab the differential analysis or the design formula box was run, or the correlation filter was applied or skipped a second time, the integration input was written without its RUV correction. The RUV-corrected matrix was saved as the data set's normalised matrix, with no correction entry and no uncorrected matrix. An integration made from such an input therefore used the RUV-corrected proteomics values where it said it used the normalised ones (the default), and its record said the proteomics data were not corrected. The input now finds the RUV step and writes the correction entry and both matrices, as it does when none of these steps was run. To correct an input saved this way, open the project in this version and press Save on the Summary tab (no step needs to be run again). Then run any integration made from it again. DIA with limpa is not affected. The proteomics results (normalisation, RUV, differential analysis, enrichment) do not change. (U-1).
 * On the integration Model tab, when the number of factors is high for the number of biological samples, the app now says so before you train. Before this change MOFA2's own warning appeared only after training, among the notes on the Results tab, in model_warnings.tsv and in the record and report. It uses MOFA2's own rule (MOFA2 warns when there are fewer than four samples per factor and advises no more than about one factor per four samples), so with 12 samples and 5 factors it states that MOFA2 advises about 3. You can still train, the default of 5 factors is unchanged, and the model and its results are unchanged. The notes of the integration record and report now also state the condition with the model's numbers, beside MOFA2's own warning. (ledger VAL-1214, Figure 6 audit).
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1228; F-4 of the U-1 audit). In the analysis record (analysis_record.json) of a DIA, DIA with limpa, label-free or TMT project, a step could list its own result as its input. This happened to the step whose table was current when that step was run again with other settings (normalisation, the limpa RUV step, or the correlation filter's Apply or Skip), or when the design formula box or the differential analysis saved its settings onto that table. Its input is now the step before it, so the record's chain of steps is complete. A record saved by an earlier version keeps the old input until "Save Workflow Arguments" on the Summary tab is pressed again; the app does not mark such a record as out of date. The record's workbook and report do not show this field. Lipidomics, metabolomics, transcriptomics and integration records are unchanged. No statistic, parameter or count changes.
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1204, VAL-820 (1)). When the proteomics enrichment runs with g:Profiler, it now reports how many of the gene names it sent came from the FASTA file's `GN=` field because UniProt gave none: for each comparison, how many of the genes in your significant list (the up and down lists together, each name counted once) and how many of the genes tested. The count is shown in the run's message ("No gene names came from the FASTA file" when it is zero), written to the download summary (enrichment_analysis_summary.txt) and kept with the enrichment step in the analysis record (`enrichment_fasta_gene_names`). A project whose protein annotation carries no record of its FASTA gene names (it was saved before this count existed, or the enrichment fetched the annotation itself because the design step had none) shows "not known" instead of a number when the FASTA names genes; save the design again to count them. Which genes are tested, the statistics and all defaults are unchanged. A run with clusterProfiler, or with the reference identifiers, does not use gene names and reports no count.
 * When the factor filter is on, the saved co-regulation legend (the export is not yet in the app) now labels the first block of numbers "All tested pairs" and, after the subset line, prints the subset's own correlation, agreement and sign sentences (the ones the Results tab shows); before, it printed the whole-set numbers and said the numbers below described the subset. The project setup log lines now show their values (for example the omic name) instead of "{current_omic_type}", and a new integration project no longer logs a warning about a missing scripts folder (no omic does now, since the app clears that folder before setup) or lists three summary folders it does not make. No statistic or result changes. (ledger VAL-1206, APP-03, APP-07).
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1203, VAL-1214 (3)). The "Scale (Median Absolute Values)" between-sample normalisation is no longer offered in any normalisation menu (proteomics, lipidomics, metabolomics, and the limpa protein QC step): it divides each sample's log2 values by one factor, which rescales fold changes, and it was designed for log-ratios, not log2 intensities. A saved analysis record or script that names it still runs and now warns that the method is no longer offered. The proteomics help text states what each choice estimates (change relative to the typical protein, or change in measured intensity; reading the latter as a change in the amount of the protein assumes that the amount loaded and the instrument response did not differ systematically between groups; None applies no further normalisation, and values from DIA-NN, MaxQuant or other software may already be normalised by that software), and the lipidomics and metabolomics help text gives the measured order of the methods and marks internal-standard normalisation alone as recommended.
 * On the integration Enrichment tab, the STRING query and the KEGG and Reactome table download now run in the background, with a Cancel button: the window keeps responding while a query waits for STRING (it can take 15 minutes or more). A cancelled, stopped or failed query keeps no result; the saved ranking stays. The STRING key goes only to the one background process that queries STRING, through its standard input, and is never written to the environment, a file or a log. Results are the same as before. (KIT-361, ledger VAL-1204).
 * Integration records and reports. The sample table (on screen, in integration_design.tsv, in the record and in the report) now lists the declared batch of each sample beside its group when a batch was declared the same way in every data set. The saved Methods draft and the recorded settings now describe the association with the declared batch when it was tested (what is re-paired, the number of arrangements, the smallest possible p-value, the adjustment). The record's "workflow" entry says "integration" instead of "LFQ". The study parameters no longer print empty "Strength of the factor ..." and "Settings:" fields. The enrichment entries of the record no longer list the KEGG or Reactome organism for a run that did not use them, and the number of terms in the table is recorded as "terms_in_table" (it was "tests"; old records are still read). The checksum of the identifier columns a reference-organism run read is recorded as "mapping_columns_sha256" (it shared the name "mapping_sha256" with the reference mapping's own checksum; both names are read). In the integration inputs, the comparison ids of every omic read "name=expression", the proteomics normalisation method is read from more places where the step recorded it, and the software block adds the commit and the build. The enrichment's "no match" count is split into features without a reference partner and features whose partner has no STRING identifier, and the group table says that an adjusted share can be below zero. The Methods draft also gives the within-medium share, its adjustment and the rule that names the pairing factor. KEGG and Reactome entries of the record no longer list STRING's species, FDR and rank direction. The proteomics normalisation method was empty in the integration input when a step after normalisation (for example the differential analysis) had been run before Save; it is now read from the normalisation step's own record when that is unambiguous. No model, statistic, enrichment answer, default or number changes. (ledger VAL-1206, APP-01, 02, 04, 05, 06, 09, 11).
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1184, D3). After "Export Filtered Data Session" on the normalisation tab the app no longer shows "Error applying proteomics step: the table or the project changed while the step ran ...". The table had not changed: the export only made the background calculation of the "What your data show" section out of date. That section is now calculated again, once, with no error message. If it is made out of date a second time in a row, it is left as it was, again with no error message. Steps that produce analysis results still stop with that message when their table changes. The analysis and its results are unchanged.
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1184, D1). Run names that are only digits (for example "50590") are now kept exactly as written when a DIA-NN report saved as a text (.tsv) file is imported, when a Spectronaut report is imported, and when a saved design file is imported. Before, with "Sanitize Sample Names" off, the Q-Value Filter step stopped with the error "Can't join ... due to incompatible types" for a DIA-NN .tsv report with such names. Two edge cases change as well: a round run name such as "100000" is no longer shown as "1e+05" (with "Sanitize Sample Names" on it now becomes "x100000", not "x1e_05"), and run names longer than 15 digits are no longer merged into one run. Other analysis results are unchanged.
 * DRAFT WORDING FOR THE OWNER (KIT-291, ledger VAL-1180). In lipidomics and metabolomics the hover text of the option "Estimate from all lipids (metabolites), within your groups" now starts with a caution about missing values: with many missing values the correction can leave very large errors in the fold change of features measured in few samples. The caution quotes simulated figures, an owner-approved exception to the KIT-400 rule that the hover texts hold no figures. The other omics and the analysis are unchanged.
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1184, D2). A reference mapping made with "Map to the reference" (proteomics), or a gene table made with "Match genes" (transcriptomics), before "Process Imported Data" was lost when the data were processed. It is now kept, with the record of the files it was made from (their names and checksums). It is used by the Enrichment tab's orthologue identifiers and is written to the integration input's reference mapping columns. Analysis results are unchanged.
 * DRAFT WORDING FOR THE OWNER (KIT-449). Two wrong-table cases are closed. A FASTA file added when an existing design is saved again to a project that had none now counts as a change: Accession Cleanup and the later steps are set aside and run again with it (a file that cannot be processed refuses the save). For enrichment results that are no longer current (the organism, the formula, the table or the differential analysis changed after they were made), the Download All Results archive is refused and the tab says they are no longer current; the tables' own copy, CSV and Excel buttons and the plots' image buttons still export what is shown.
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1184, D4). The organism (Organism Name and Taxonomy ID) chosen on the proteomics import screen, or saved later with Import Existing Design, is now written to the analysis record (analysis_record.json, a new "organism" entry) and to the "Organism Information" lines of study_parameters.txt. Before, it was kept only in the import summary and, for a mixed-species FASTA, in the study parameters' mixed-species section. Analysis results are unchanged.
 * DRAFT WORDING FOR THE OWNER (ledger VAL-1203, item 4). The analysis record now says where the organism came from, beside the organism: chosen by you in the app (on the import screen, in the mixed-species organism window or when you import an existing design), read from the FASTA file, or the unchanged default (Homo sapiens, 9606). The analysis record .xlsx has a new "organism" sheet and the .docx record a new "Organism" section with the organism, its taxonomy ID and that source. The source shows "not recorded" for a record saved before this change and whenever the source is not known, for example after a mixed-species FASTA import that continued without an organism being chosen in the window. When a project saved with this version is reopened (Load Filtered Session or a peptide checkpoint), the app takes the project's organism back: Import Existing Design offers it instead of Homo sapiens, the Enrichment tab's Organism Taxon ID starts at it instead of 9606, and an organism changed in Import Existing Design is applied as in a session that was never closed. Before, a reopened project started at Homo sapiens (9606) in both places, and a folder import left as offered switched the project to Homo sapiens. Projects saved by earlier versions still start at Homo sapiens. No other analysis result or default changes.
 * DRAFT WORDING FOR THE OWNER (KIT-446). The release metadata is added for the paper's release: `CITATION.cff`, `citation("MultiScholaR")`
   and `.zenodo.json` (software citation and archive metadata), the package URL and bug-report address, a corrected package
   description and README (transcriptomics named, no macOS claim, the installers named by platform), and the licence stated
   as LGPL 3.0 or later in every file. The package now asks for R 4.6.0 or later, the R version the application and its
   results are verified on (4.6.1); the installed application carries its own R.
   The Citation line of the analysis record's supporting-information report now shows this entry.
 * KIT-445 (DRAFT WORDING FOR THE OWNER). Transcriptomics limma-voom now moderates the variances with eBayes(trend = TRUE, robust = TRUE),
   as every other limma analysis in the package does (it used eBayes' defaults, trend and robust off). The analysis record names the
   moderation it ran under, and a record made with the earlier version replays under the earlier setting. The count of shuffles in the
   test notice and recommendation text comes from a re-run of the check under this setting (see the KIT-426 notice).
 * KIT-445. The normalisation progress display no longer says "Running RUV-III batch correction..." when
   RUV is skipped. The integration tabs no longer show the methods-ledger vocabulary ("decided", "methods ledger INT-2 ..."); the Import
   list shows the time a data set was saved in the computer's time zone (it showed UTC); the top-features table shows a gene's name
   without the data set after it; after "Assign" in the design builder the three factor boxes show "Select Factor" again.

 * DRAFT WORDING FOR THE OWNER (KIT-431). On Windows each step's worker now runs under an operating-system memory limit equal to the
   limit the application already works out for the step. Windows refuses the memory a worker asks for beyond the limit, so the limit
   holds; the application stops the step and reports it as a memory-limit stop, as on Linux with systemd, when Windows tells it
   (Windows does not guarantee that message; if it does not arrive the step ends as an ordinary failure or at its time limit, and the limit still held).
   The limit applies to each step's worker (and any process the worker starts), not to the whole application. The Linux plain launcher
   (used where systemd cannot hold the limit) and steps that run inside the application (macOS, and any computer where the plain
   launcher cannot start) have no hard limit: the limit is used only to size the work. If Windows cannot apply the limit to a step,
   the step runs without it and its record says so.
 * DRAFT WORDING FOR THE OWNER (KIT-440). On Linux, the program's R now uses the standard reference matrix library (the one the Windows
   program and the test machines use) instead of an optimised one whose arithmetic depended on the computer's processor. The computer's
   own system library still does the basic maths functions, and the integration step's Python keeps its own matrix library, so this
   does not mean every digit is the same on every computer. The installed program was checked so far on two AMD processors, where
   every analysis matched its stored reference; the test setup with the same R and matrix library also matched every stored reference
   on the Intel processor on which the earlier differences appeared, but the installed program itself has not yet been run there.
 * The integration input can carry the differential analysis results of
   each data set (log2 fold change, p-value, BH-adjusted p-value per feature and comparison; a new file da_<view>.parquet and a
   block in the manifest, inside the same input version), for proteomics and transcriptomics only; lipidomics and metabolomics do not
   carry one. The saved status is current, none, stale or unavailable; a save with
   no current differential analysis still succeeds and says why. The protein feature table gains a column of the gene names of
   all members of a protein group. Integration imports the tables, and a new internal function pairs transcripts with proteins
   by gene and counts agreement between the two layers. No existing result changes; the view itself is not yet in the app. (KIT-436, stages A and B).
 * DRAFT WORDING FOR THE OWNER (KIT-432). For organisms outside the 13 that g:Profiler serves, the Enrichment run now shows, for each
   tested comparison, how many of its tested proteins have a Gene Ontology annotation, warns when fewer than 50 percent do, and
   stops with an explanation when fewer than 10 percent do in a comparison that has a list (the tests then describe too small a
   part of the genome to mean much). A comparison with no annotated protein at all keeps its earlier explanation. Results above
   10 percent are unchanged. Analyses recorded before this rule replay without it. The proteomics Enrichment tab also offers
   "My own file" under "Gene Ontology annotation": a csv, tsv or txt file with a protein identifier column and a Gene Ontology
   column replaces the UniProt lookup for that run (nothing is merged with UniProt), and the analysis record names the file by
   its name, size and SHA-256.
 * DRAFT WORDING FOR THE OWNER (KIT-418). The Enrichment run now runs in the background with a Cancel button, so the window keeps
   drawing during the wait (g:Profiler can take several minutes). Cancel stops the run, saves no results and leaves the tab and
   the pathway folder as they were; Run is disabled while the analysis is running, and a result that arrives after the
   differential analysis changed is discarded with a notice. When the reference-mapping option is on, a supplied reference's UniProt
   fetch inside the run also runs in the background. The results and the saved record are those of the in-process run; an error
   message can be shortened (the text after a question mark is cut, and accession-like tokens are replaced). No result changes.
 * Two new internal functions draw the co- and anti-regulation result as a figure for print
   (a single-column 84 x 120 mm or a double-column 177 x 150 mm page; text of at least 6 pt; two axes, each one arrow with one label, and
   no grid lines; a pdf with its fonts embedded, written with the Cairo package, which does not round glyph advances to whole device units, or a png at 600 dpi) and save it with its source tables (every feature with its pair, the counts and statistics, the settings) and a draft
   legend into `results/.../coregulation/`. A pdf is refused, with a sentence that offers the png, where Cairo graphics are not available. The Cairo package is a new Import (and part of the installers).
   A cell with more genes than fit with their names names the genes with the largest change (the order of the cells) and draws the next
   ones without a name, up to what the cell holds; the rest is counted ("+ n more not drawn"). An optional second pdf draws the genes of the
   eight cells outside the centre (the kept subset when the filter is on) over as many pages as needed, with the page number and the range of
   genes of each cell; it is refused before anything is written when a gene name is wider than a cell or when it would pass 300 pages.
   Nothing is computed that the result does not already hold; the view and its Save button are not yet in the app. (KIT-439).
 * The integration step gains an interactive co- and anti-regulation view, behind the
   option MultiScholaR.coregulation_view (off by default; the option is set to TRUE to try it). Each gene is drawn as a pair of
   markers, RNA above and protein below, coloured by log2 fold change and sorted into nine cells by what each data set did; a
   click, a search or a table row shows the gene's numbers. With the option on, the Results tab points to the view where both
   data sets share a comparison; with it off nothing changes and the cross-omic concordance table is untouched. (KIT-438).
 * Integration enrichment against STRING can use the reference organism mapping: when the
   reference mapping tool is switched on and a mapping has been made, the Enrichment tab offers to send STRING the reference
   organism's identifiers for the features of a proteomics or transcriptomics data set (for a strain that STRING does not have). The
   result says how many features matched, were ambiguous or had no match, and warns when fewer than half matched. Of several
   features on one identifier the one with the highest mean is kept. The mapping has not been validated yet. With the tool off,
   nothing changes; no other result changes. (KIT-433).
 * DRAFT WORDING FOR THE OWNER (KIT-443 PRE-1). In the installed program started with the test setting
   (`MULTISCHOLAR_TEST_FEATURES=1`), the reference mapping is also on for the session. Without the setting nothing
   changes: the mapping stays off.
 * The integration Results has a second table, "Factors and the pairing", beside
   the table of factors against the groups (which is unchanged). When the samples declare a batch (a pair label) and each batch holds
   exactly one sample of each medium, each factor is tested against the batch by re-pairing within medium: every arrangement of one
   medium's samples to the batches that keeps each sample in its medium is compared (720 for six pairs), never a random sample, giving
   an exact p-value per factor, adjusted over the factors. The factor with the smallest adjusted p-value is named as the pairing factor
   only if it is 0.05 or less. A design that does not fit (or has more than 100,000 arrangements) says so and gives no p-value. Beside the exact p (VAL-1085), the table gives the
   factor's share of all variation between the pairs and the share of the variation within media that lies between the pairs, adjusted on
   the two-way degrees of freedom. A batch declared in some data sets but not alike in all, or removed before training, gives a reason
   instead of a p-value. The table
   is saved as factor_batch_pairing_association.tsv and in the record. No existing result changes. (KIT-443 PRE-2, VAL-1076).
 * DRAFT WORDING FOR THE OWNER (KIT-444). The protein annotation lookup (after Save Design, and for a user-supplied or
   current-release reference) asks UniProt for the declared organism with `taxonomy_id` (the taxon and every taxon below
   it) instead of `organism_id` (that exact taxon only). UniProt files many entries under a strain rather than the species
   (S. cerevisiae histone H4, P02309, sits under strain S288C, 559292, not 4932), so a project declaring the species could
   get no GO annotation at all with the organism filter on. A declared species or strain with no taxa below it gets the
   same entries as before; a taxon above species level (a genus, for example) now also takes in the species below it.
   The analysis record says "taxonomy_id" instead of "organism_id". An annotation table cached by an earlier version with
   the organism filter on is not reused: the next Save Design fetches it again from the current UniProt release, so
   UniProt must be reachable then (if it is not, that run has no annotation; the earlier table is not used). A project
   keeps the annotation it already has until Save Design is run again. Tables fetched without an organism term (Mixed
   species FASTA) are unchanged.
 * DRAFT WORDING FOR THE OWNER (KIT-434). Declared technical replicates are no longer fitted as a block when their estimated
   correlation is at or below 0.05 (negative, zero or small): the replicates of each biological unit are averaged and the
   unit means are tested, for proteomics (all routes), lipidomics and metabolomics, each assay on its own estimate. The test then
   has one sample per biological unit; the replicates are never treated as independent samples. One notice per run gives the
   estimate, the cause most often seen (replicates measured in different runs with the run not in the design) and the
   N measurements averaged into U samples; the record and the report state it. Above 0.05 the block fit is unchanged. A DA
   saved before this change replays as it was made; a record that names another rule, or a replay that decides the replicates
   differently from the record, is refused. A feature whose RUV factor or batch cannot be estimated on the unit means is
   not tested and is counted in the notice, the record and the report.
 * DRAFT WORDING FOR THE OWNER (KIT-441). The two options that put the batch you entered in the statistical model are now shown
   in every omic without the test-features switch, whenever your design declares a batch (they stay closed, with the reason, when the
   batch cannot be estimated). For a TMT project (a Proteome Discoverer TMT import) whose design declares a batch, normally the
   plex, with at least two levels, the RUV tab now opens on "Use the batch you entered in the model" instead of no RUV, as is usual
   for multi-plex TMT; you can still choose another option, and a project saved with another choice replays with that choice. In
   the real multi-plex TMT data of KIT-295 run 3, no RUV found 1 of 40 true differences and the batch in the model found 37 of them
   with 1 false. In DIA with limpa (batch in the model), lipidomics and metabolomics (both options) the table says "Not advised".
   LFQ, DIA with IQ and every other omic keep their defaults.
 * Integration enrichment no longer says that features "matched" a database when only the
   form of the identifier was checked. For STRING, a name look-up before the submission counts the identifiers sent, those STRING has an
   entry for and those it has none for; the counts are saved with the answer (a new STRING answer has a new checksum; an older one
   reads as "not recorded") and are returned by integrationEnrichFactor(). For KEGG and Reactome, the identifiers found in the
   downloaded pathway table are counted apart from those in the right form. STRING results now carry the independence caution, the
   publication count and a limits clause in the Methods text. Per-omic enrichment tests a list of 1 to 4 proteins as before and
   flags it (tab, record and report). No ranking, p-value or term list changes. (KIT-429).
 * DRAFT WORDING FOR THE OWNER (KIT-430). The installers for Windows and Linux leave out files the program never reads when it
   runs (Python test folders, caches and debug files; the help pages, vignettes, installed tests and C++ header files of the
   bundled R packages). The installed program has about 24,300 files instead of 51,300; the Windows installer is 571 MiB
   instead of 783 MiB, and the Windows installer now unpacks straight into the program folder instead of unpacking to a
   temporary folder and copying: on a GitHub test machine a silent install took about 64 s, where the earlier installer took
   261 s and 352 s in two measurements. Help pages (`?`, `help()`) are not available in the bundled R; the app does not use
   them. No result changes.

 * DRAFT WORDING FOR THE OWNER (KIT-422). When none of the protein identifiers is a UniProt accession, Enrichment's refusal no longer
   tells the user to save the design again (that cannot help); it says that UniProt annotation needs UniProt accessions. Other
   reasons keep the old text. No result changes.

 * DRAFT WORDING FOR THE OWNER (KIT-390). When no protein identifier is a UniProt accession, the notice no longer points to a
   reference-mapping panel that this version does not show, and it says that enrichment cannot be run. The import screen now says
   which FASTA files give UniProt gene names. No result changes.
 * DRAFT WORDING FOR THE OWNER (KIT-385). The box that stays on the import screen after a finished import, for every omic, now
   ends with: "After the import, the next step is the Design Matrix tab. You import the data once; each later step has its own
   button." It does not appear while the data is processing, while the organism is awaited, or after the organism is cancelled.
 * DRAFT WORDING FOR THE OWNER (KIT-381). In a web browser, the folder windows (the project folder in Experiment Setup and the
   two Import Existing Design folder windows) no longer offer "Create new folder". In the desktop app the computer's own window
   is used (see the next item) and it may still offer "New folder". MultiScholaR creates the project folder itself, so
   the setup window now says: "MultiScholaR creates a new folder, named with the experiment label, inside the folder you
   choose. You do not need to create it."
 * DRAFT WORDING FOR THE OWNER (KIT-382). In the desktop app (a full installer, not a patch), the Browse buttons now open the
   computer's own window for choosing a file or folder, and the chosen path appears in the path box beside the button. If that window
   cannot be opened, a notice asks you to type or paste the path instead. In a web browser the earlier file chooser is unchanged.
   The window opens where the computer chooses, so Import Existing Design no longer opens at the project base folder.

 * DRAFT WORDING FOR THE OWNER (KIT-414). If the project folders for a newly ticked analysis cannot be set up after the first
   analysis has started, the app now shows a notice, hides the "setting up" notice and stays open, instead of closing. Untick and tick the
   analysis again on the home page to try again. The leave-out check's reason for refusing a batch when there are too few batches now says
   how many there are and that at least four are needed (it said "fewer than three"), which is the rule that was already applied.

 * DRAFT WORDING FOR THE OWNER (KIT-373). After "Continue" in Experiment Setup the app now shows a notice ("Setting up the
   project and opening the analysis. This can take a minute.") and a busy spinner, and Continue can no longer be clicked a
   second time while the first click is being handled; if the setup window stays open (a missing folder or label), Continue
   works again. The busy spinner also appears on any output that is recalculating, in every tab. The log file now records
   how long each step after "Continue" and each drive listing takes. No result changes.

 * The saved integration record now shows, in the leave-out check's section, the limit on the
   share of the samples one batch may hold (the provisional quarter) and the largest share of the samples left out in one
   refit, so a record shows which limit chose the unit. A model trained by an earlier development build has the section
   without these two values (recorded as null). Nothing else in the record changes. (KIT-413).
 * DRAFT WORDING FOR THE OWNER (KIT-412). Saving a proteomics design now looks up the protein annotations in UniProt in a
   separate background process when they are not already stored in the project, so the window keeps drawing and the
   "Retrieving UniProt Annotations" window has a Cancel button. A cancelled lookup keeps your design, retrieves no annotations
   and says so; it is recorded in the analysis record as not completed.

 * DRAFT WORDING FOR THE OWNER (KIT-375). The log file the desktop app writes (Help > Open the logs folder), which you can send us, now holds the same
   messages as the log panel in the app (information, warnings and errors), including errors that were shown only in the
   panel before. Like the panel, it can contain your own run names, group names, sample column names and file paths, and also error messages, which can quote parts of your files, and file paths, which on Windows include your account name. API
   keys are never written. Errors raised inside a background step stay in that run's own log in the run folder.

 * DRAFT WORDING FOR THE OWNER (KIT-359). A saved design folder now records the supplied RUV control list (the file
   ruv_control_list.txt) and the order in which you added the groups (in manifest.json), for every omic. Reopening the folder
   with Import Existing Design restores the control list for every omic, and the group order for transcriptomics, whose plots
   and tables follow it; before, the control list was not restored from the folder, so a reopened design could run RUV without
   the list you supplied, and the groups came back in the order they first appear in the design file. For lipidomics,
   metabolomics and proteomics the order is recorded and the import tells you so, but their plots and tables still list the
   groups alphabetically. A folder saved before this change has no record of either: the control list is left as it is, and
   the import says which group order it used (transcriptomics) or that none was recorded. A control list file that cannot be
   read stops the import.


 * DRAFT WORDING FOR THE OWNER (KIT-369, KIT-387, KIT-384). The proteomics Import Existing Design window now shows the
   organism of your session in its Taxonomy ID and Organism Name boxes (human only when none is set). Before, it always
   showed human (9606), and importing a folder saved by MultiScholaR with the boxes unedited replaced your session's organism
   with human. The window now says these fields are only for a saved folder, and its taxonomy help names NCBI Taxonomy.
   A saved folder does not record its organism, so after a restart the box still shows human until you set it.

 * DRAFT WORDING FOR THE OWNER (KIT-402, interim guard). A Spectronaut report read with the PEP.Quantity (peptide-level)
   option is now refused at import with "This file has peptide-level quantities from Spectronaut (PEP.Quantity). This version
   of MultiScholaR cannot analyse them yet. Please export protein quantities (PG.Quantity), with one row per protein group and
   run, and import that file instead." Before, the import was typed as a label-free (LFQ) analysis and failed later at Save
   Design. Protein-level Spectronaut reports and every other format are unchanged.
 * DRAFT WORDING FOR THE OWNER (KIT-405). A Spectronaut protein-level (PG.Quantity) report with one row per precursor now
   imports with PG.Quantity read once for each protein group and run, never summed, and Save Design no longer fails on it.
   Columns that differ between the rows of one protein group and run (for example EG.Qvalue) are not carried. A file whose
   repeated rows give different PG.Quantity values for the same protein group and run, or a value on one row and none on
   another, is refused: "This Spectronaut file gives more than one PG.Quantity for the same protein group in the same run
   (<n> cases; for example <protein group> in <run>). MultiScholaR cannot tell which one is right. Please export the report
   again with one PG.Quantity for each protein group in each run."
 * DRAFT WORDING FOR THE OWNER (KIT-400). The unwanted-variation (RUV) section of the Normalization tab is simpler. The
   approach of earlier versions is no longer offered in the interface. Projects saved with it reopen and replay unchanged,
   and their last-run summary says that this version no longer offers it; running the normalization again uses the approach
   selected in the list. The simulated false discovery and power figures, the "how to read the figures" text and the
   simulation numbers in the notes and in the explanation of how the number of factors is chosen are gone; each approach now
   has a short "When to use it" note. The reason an approach cannot be chosen is still shown. "What your data show" is
   closed until you open it and says that its plots are calculated from your own data.
 * DRAFT WORDING FOR THE OWNER (KIT-380). Every "select file" and "select folder" button in the import steps, Import Existing
   Design, the DIA peptide checkpoint and the DA saved session now has a box beside it, "Or type or paste the full path". On
   Windows, paste the path that Explorer's "Copy as path" gives; the quotes are removed for you. Choosing a file with the
   button fills the box. A path that is not complete, not found, a folder where a file is needed (or the reverse), or a file of
   a type the step does not take is refused with a message, and nothing changes. The user's home folder is now the first place
   in every file list (Import Existing Design lists the project folder first, then Home). No results change.
 * DRAFT WORDING FOR THE OWNER (KIT-416). The TMT report no longer says the proteins were quantified by Proteome Discoverer when MultiScholaR rolled up a peptide-spectrum match export; it follows the recorded roll-up, and an analysis whose record names no Proteome Discoverer import file and holds no roll-up states that the route is not recorded. A protein-level Proteome Discoverer import keeps its current paragraph.

 * DRAFT WORDING FOR THE OWNER (KIT-408). The LFQ report's import paragraph now names the search engine recorded for the
   analysis (MaxQuant, FragPipe or Spectronaut) instead of reading it from the Experiment Label. When no engine is
   recorded, it says so and names none.

 * DRAFT WORDING FOR THE OWNER (KIT-415). A proteomics import filtered to one organism (mixed-species FASTA) no longer stops the design step with "saved
   import metadata is missing or mismatched": Save Design and Import Existing Design now work after the filter.

 * DRAFT WORDING FOR THE OWNER (KIT-409). The LFQ report's MaxQuant and FragPipe import paragraphs now state the import choices
   the analysis record holds: whether LFQ (MaxQuant) or MaxLFQ (FragPipe) intensity columns or the raw Intensity columns
   were used, and which contaminant and reverse (decoy) rows were removed, including when an option was turned off or the
   file lacked the columns. Analyses imported before this build say that these choices are not recorded until the data
   are imported again. No numbers change.

 * DRAFT WORDING FOR THE OWNER (KIT-419). After a proteomics import is filtered to one organism (mixed-species FASTA), the
   Data Summary on the import tab now shows the rows, runs, protein groups and peptides of the filtered table. Before, it kept
   the counts from before the filter (for example 8 protein groups when 4 remained). Display only: no result or saved file changes.

 * DRAFT WORDING FOR THE OWNER (KIT-376). The desktop app's log file (shell-*.log, Help, "Open the logs folder") now records
   when the window's page crashes, when one of the app's helper processes stops, when the analysis engine (R) stops
   unexpectedly, and when the app itself hits an unexpected error. These lines take no new route and carry no data contents or
   keys; file paths outside the app's own folders are shortened to their last folder and file name, which can still hold a
   project or sample name. Full installer only.

 * DRAFT WORDING FOR THE OWNER (KIT-417). In a metabolomics or lipidomics vendor table, a sample column that holds both
   numbers and text (for example "<LOD") was left out of the import with no message. The import card now names the column
   and the first value that is not a number, the import goes ahead without that column, and the processing log records it.
   A sample column whose text cells were read as missing values (the usual case in a large file) is now counted and named
   per sample in the same way; those values stay missing as before. No imported number changes.
 * DRAFT WORDING FOR THE OWNER (KIT-420). A standard MetaboLights MAF table (one with the columns
   `metabolite_identification` and `database_identifier`) imported as metabolomics or lipidomics no longer offers its
   annotation columns (`mass_to_charge`, `charge`, `retention_time`, `smallmolecule_abundance_*`, and others on the MAF
   list) as samples. Before, those that held numbers were imported and analysed as samples. Other table layouts are read
   as before.
 * DRAFT WORDING FOR THE OWNER (KIT-410). A quantity or sample column that was empty in the rows the file reader first looks
   at no longer loses its numbers. Before, the numbers further down read as missing values with no message in every
   proteomics import (DIA-NN, Spectronaut, FragPipe, MaxQuant, Proteome Discoverer); in a Proteome Discoverer .xlsx they
   became 1; a metabolomics or lipidomics sample column of this kind was left out of the import or refused as
   "non-numeric"; and in a saved design reopened with the project, that column's values were missing. Such a column is
   now read a second time as text and judged by the rule of its own omic: in proteomics, empty cells stay missing,
   "NaN", "Filtered" and "n.q." are counted and reported, and other text refuses the import; in metabolomics and
   lipidomics a column becomes numbers only if every cell is blank, NA or a number. A proteomics quantity column that is
   empty throughout now comes back as numbers (all missing) instead of logical. A proteomics quantity column holding
   TRUE/FALSE marks is now refused as text that is not a number (before, TRUE was read as 1). A transcriptomics count
   table with blank cells is still refused, and its message now counts only the blank cells; a count column of numbers
   and text is now refused as "counts must be numeric". Known limits: a metabolomics or lipidomics column that matches
   no annotation name, is blank at first and holds numbers later (for example a 0/1 flag) is now a sample column, as
   it already was when dense; a late text value in a Proteome Discoverer .xlsx column that is already numeric becomes
   missing and is not counted; a metabolomics or lipidomics sample column with any text is still left out (KIT-417);
   late text in a column of the file that was empty at first is now kept as text, so a sparse name or comment column is
   recovered. The second read costs one more pass over the file, for each table that has a column of this kind.
 * DRAFT WORDING FOR THE OWNER (KIT-368). After Import Existing Design, the design builder now shows the design that was
   imported. Before, the builder kept its earlier table (every run unassigned, or the previous design), while the design the
   session had committed was the imported one, so you could not tell whether the import had worked, and Save Design could
   commit the table on screen instead. This applies to proteomics, lipidomics, metabolomics and transcriptomics, for the
   design-only import and for reopening a saved folder. Runs of your data that the imported design does not hold are shown as
   unassigned; runs in the file that are not in your data are left out and named. The groups come back in the order the
   import used, so the next Save keeps that order (before, saving after reopening a folder could put the groups back in the
   order they first appear in the design file). When the import asks first (a changed design after later steps), the builder
   follows once you confirm and the design is saved; if you cancel, it is left as it was. Reset is unchanged: it returns the
   groups to the order they first appear, so a Save after Reset records that order.
 * DRAFT WORDING FOR THE OWNER (KIT-407). The transcriptomics differential expression step now offers a choice of test: the edgeR
   quasi-likelihood F-test, limma-voom, or the Wilcoxon rank-sum test (two groups of at least 8 samples
   each, no batch or unwanted-variation terms; a run in which a comparison does not qualify is refused before it starts). The choice is recorded with the result, and the model text and
   the record name the test that was run. Older records replay with the edgeR test.
   With the edgeR test selected, a note names each comparison whose smaller group has 20 or more samples (DRAFT; KIT-426 below
   replaces it with a recommendation).
   The report's Methods paragraph and the RUV summary name the test that was run; the interactive volcano plot is drawn for limma-voom and is not available for the Wilcoxon rank-sum test.

 * DRAFT WORDING FOR THE OWNER (KIT-426). The transcriptomics differential expression step now recommends and pre-selects a test
   from the design. When every comparison has at least 20 samples in its smaller group (technical replicates counted once), the
   Wilcoxon rank-sum test is pre-selected, as recommended for large studies by Li and colleagues (Genome Biology 2022);
   limma-voom is pre-selected instead when the model has a batch or unwanted factors, or a comparison is not a plain difference
   between two groups; otherwise the edgeR quasi-likelihood test stays pre-selected. A notice above the Run button says why and
   gives the app's own check on shuffled labels (175 of 200 shuffles with a false result for edgeR against 7 for limma-voom and
   5 for the rank test, at 50 per group), and that the evidence at 20 per group is thin. Your own choice is never changed
   during the session; a reopened project with no result gets the recommendation, while one that holds a result starts with the
   edgeR test (its earlier test stays in its record; select a test to run it again). The Wilcoxon
   rank-sum test is now refused for a comparison whose two coefficients are not exactly +1 and -1 (for example A + B or
   (A - B)/2). No numeric result of any test changes.

 * DRAFT WORDING FOR THE OWNER (KIT-360). STRING enrichment now waits up to about 15 minutes for large gene lists, and a
   timeout now says how long it waited and STRING's last status.
 * DRAFT WORDING FOR THE OWNER (KIT-401). Transcriptomics: the Technical Replicates tab of the design builder now explains
   the two kinds of RNA-seq technical replicate (lanes of one library, and separate libraries or batches). This version adds
   both kinds together when you mark them, and an unmarked repeat is counted as an independent sample. The reason shown for
   the unavailable "within your technical replicates" RUV choice is reworded. Text only; no result changes.

 * DRAFT WORDING FOR THE OWNER (KIT-389). The control-features box on the Design tab now has one line saying what it is:
   leave it empty unless you have features known not to change between your groups.
 * DRAFT WORDING FOR THE OWNER (KIT-392). Design builder, every omic: the selected runs in "Select Runs" are cleared after
   each successful Assign, so the next group no longer starts with the previous runs still selected (before, a run left in by
   mistake was silently re-assigned to the next group). The runs stay in the list. A refused Assign and Assign Batch keep the
   selection. Because the selection is empty after an Assign, the "Starting replicate number" box disappears until runs
   are selected again.

### Test build 20261209, patch 2

 * DRAFT WORDING FOR THE OWNER (KIT-353). A label-free (LFQ) proteomics design saved by "Save Design" can now be reopened with
   Import Existing Design in a new session. Before, it was refused with "Missing required columns in data_cln: Abundance",
   because the new session did not know the project's workflow type and read the data as TMT. The type is now read from the
   saved folder's config.ini, where Save Design records it, and it takes precedence over the type of the current session (the
   log notes when the two differ). A project saved on the limpa route (DIA-NN with limpa) and reopened from another project
   folder used to come back silently on the standard DIA route; it now reopens with the route it was saved with, so its
   protein quantification now follows that route. TMT and standard DIA projects reopen as before. A saved folder that names
   a workflow type proteomics does not use is refused with a message naming it.
 * DRAFT WORDING FOR THE OWNER (KIT-353, owner decision). A saved proteomics design folder that does not record its workflow
   type (no config.ini, or one without the type) is no longer opened by guessing the type from the data (before: protein-level
   data as TMT, peptide data as DIA). Import Existing Design now stops with: "This saved design folder does not record its
   workflow type (DIA, DIA-limpa, LFQ or TMT). Save the design again from the original import." Folders saved by Save Design
   record the type and are not affected.
 * DRAFT WORDING FOR THE OWNER (KIT-354). A transcriptomics project saved after you removed samples in the design builder now
   reopens with Import Existing Design: the removed samples stay removed and the groups are in the order they first appear in the saved design file (as for any imported design). Before, the
   folder was refused with "count column(s) not in the design". A count column that is in neither the design nor the removed
   samples is still refused. No result changes.
 * DRAFT WORDING FOR THE OWNER (KIT-358). Lipidomics and metabolomics: Save Design now accepts a design from which you removed
   samples in the design builder; before, the save was refused with "missing mapped sample column(s)". A project saved this
   way reopens with Import Existing Design, with the same samples and data. A sample that you leave without a group (and did
   not remove) is still refused at save, with a message that names the samples. Two samples with the same name (for example after renaming a sample to the name of a removed one) are refused at save: "Two samples have the same name: WT_4. Rename one of them before saving." A sample column that is still in the saved
   data but not in the design is still refused on reopen. Existing projects and their results do not change.

### Test build 20261209, patch 1

 * DRAFT WORDING FOR THE OWNER (KIT-350). Import Existing Design now accepts a folder that holds only the design file
   (design_matrix.tab, with contrast_strings.tab if you have one) and applies it to the data you have already imported; before,
   the folder also had to hold data saved earlier by the app, so a design prepared elsewhere could not be used the first time.
   This now works in proteomics, lipidomics, metabolomics and transcriptomics (transcriptomics gains the Import Existing Design
   button). If the folder has no design_matrix.tab, or several files whose names start with "design" and end in ".tab", you
   choose which file to use. The design's sample names must be those of the imported data, as written or after the same name
   cleaning the import applies (each name cleaned on its own: lower case, characters replaced; "Sanitize Sample Names"); if
   they differ, or two names become the same after cleaning, the import is refused and the differing names are listed (up to
   10 per side). The imported design is saved as a design built in the app would be (batch, technical replicates and factor
   columns included; the project files are written). A design saved by the app is imported as before. Without imported
   data, the import asks you to import your data first.
 * DRAFT WORDING FOR THE OWNER (KIT-351). An error while saving the design (Save Design, every omic) no longer ends the
   session: one plain message is shown (the detail goes to the log), the "Processing Design Matrix" window closes, and the
   app stays usable; a proteomics design refused for its contrasts or a missing folder closes the window too. The project
   folder can no longer be changed, or the project overwritten, once the analysis tabs have been opened; the app says so and
   asks for a restart, instead of continuing to save to the first folder. With "Mixed species FASTA" on, the UniProt
   annotation after Save Design now covers the accessions of every organism in the FASTA, not only the selected one (VAL-857;
   in the tester's HYE100 data 2,999 of 6,442 were annotated before), so proteins of the other organisms can enter enrichment
   when its organism filter is off. Single-species imports are unchanged. The UniProt lookup after Save Design is also faster:
   up to 100 accessions per request and a shorter pause between requests, with the same retry on busy or failing responses.
   Every UniProt lookup returns its entries in the order of the requested accessions (the same entries as before), so the
   enrichment record's annotation hash of the same answer differs from earlier versions.
 * DRAFT WORDING FOR THE OWNER (KIT-351). When the connection between the page and the analysis engine is lost, the page
   now shows a box above the grey screen: "The connection to the analysis engine was lost. Any work up to the last completed
   step is saved in your project folder. Close MultiScholaR and start it again." No result, threshold or default changes.

### Changes to results

 * Integration module, from the sepsis deep
   dive. The Results tab says which factors the data support: the model is trained again leaving out one sample at a time
   (one batch at a time when three or more batches are declared, none holds more than a quarter of the samples (provisional, VAL-913) and none follows the groups; ten folds when
   there are more than 24 units), each factor is matched to its closest factor by the feature weights, and a factor is
   `supported` when the median of its correlations is at least 0.8, the lowest is at least 0.5 and it is not flagged as
   resting on one sample (flagged when one sample carries more of the factor than 99% of factors do in normally
   distributed data of the same size); written to `factor_support.tsv`. This adds one more model training per sample (or
   batch) up to 24, and ten above that, per model; the check can be turned off (`support_check`, VAL-864). The factor-to-group test now gives the share of variance between groups with a permutation p (exact up to
   100,000 arrangements, otherwise 10,000 random ones), with the number of arrangements and the smallest p the design
   allows, instead of the analysis-of-variance p (still selectable). Transcriptomics genes below 2 log2 counts per million
   (4 per million) in the smallest group's number of samples are left out before the variance selection (setting
   `min_expression`; 2 to 7% of genes in the sepsis data). A replay of an integration record saved earlier uses this rule
   for transcriptomics, so its model can differ, and the replay result says so (`notes`). The Results tab states each data set's share
   of the model, and a protein-against-RNA fold-change table with their correlation is written
   (`cross_omic_concordance.tsv`). New optional setting, off by default: remove the group averages (and the declared batch)
   before training (`remove_before_training`). (KIT-349, VAL-850 to VAL-856, VAL-860 to VAL-864).

 * DRAFT WORDING FOR THE OWNER (KIT-325, VAL-730, VAL-731). In the differential analysis of every proteomics route,
   lipidomics and metabolomics, Benjamini-Hochberg adjusted p-values now decide which features are called significant
   (threshold unchanged at 0.05); before, Storey's q-value did. Both columns are written side by side, and the volcano
   plots, counts, heatmaps, record and report follow the one that decided. Storey's q-value is a setting on the DA tab
   (Decide significance by) and is recorded and replayed; results saved before this change are read as Storey.
   This holds for the app's routes. The scripted legacy functions (`protein_deAnalysisWrapperFunction`, the S4
   `plotVolcanoS4` and `plotNumSigDiffExpBarPlot` methods, `printCountDaGenesTable`, `countStatDaGenes`) keep their Storey
   defaults unless given the column; the output functions take the column from the results they are given. Transcriptomics is unchanged.

 * DRAFT WORDING FOR THE OWNER (KIT-334, VAL-821). No removal of unwanted variation (RUV) is now the default in every omic
   (proteomics on every route except DIA with limpa, lipidomics, metabolomics, transcriptomics): the normalisation tab opens on "no RUV", the
   differential analysis fits the model of your experimental design alone, and the tab and the result of a run say that no RUV
   was applied and that RUV is available. No RUV option carries the "Recommended" badge any more. Every RUV approach stays
   offered and computes exactly as before when you choose it. A control list entered in the design tab still selects the
   supplied-controls approach. Saved projects and analysis records keep the RUV setting they used. Exception: DIA with limpa
   keeps RUV with the group design (all proteins as controls) as its default, because in simulation analysis without RUV did
   not hold the 5% false discovery target there (VAL-832).

 * Output defects of the integration module found by the sepsis
   deep dive; no computation changes. The record's `sample_match.tsv` now lists every run in the model with its biological
   sample (omic, run, biological sample), and the report shows the same table, so a shift of runs between omics can be
   seen. MOFA2's warnings from the preparation step (for example too few samples) are kept with the model, in the record
   and in the report's notes. The agreement of the factors across seeds is no longer presented as stability: MOFA2 starts
   from a principal component analysis, so the seeds gave the identical model, and the Results tab, `factor_stability.tsv`
   and the report say so. A sample that lacks a data set is marked in `factor_values.tsv`, in the factor plots and maps
   (a ring) and in the factor-against-group table, which also says per factor how much of it rests on data sets a sample
   lacks. Proteins are named by gene (`reference_gene`, with a product where the feature table has one) in the tables and
   plots, and display names are unique across and within data sets. The overall-level note names the data set and no
   longer says "rather than biology" of a factor most of whose variation lies between the groups (R-squared of its values at least 50%, under every association test, VAL-849, VAL-910, VAL-912); the association tables give R-squared adjusted for the numbers of samples and groups beside it, and the Kruskal-Wallis table gives that test's own rank-based share (never compared with 50%). The report says that per-factor
   shares do not add up to the total and that dividing each data set by its standard deviation makes almost no difference under
   per-feature scaling. The model input is written to `mofa/inputs` (one file per data set) when results are saved, and an
   integration project no longer creates the three empty summary folders (`QC_figures`, `Publication_figures`,
   `Publication_tables`). (KIT-348, VAL-847 to VAL-849).

### New features

 * DRAFT WORDING FOR THE OWNER (KIT-341, VAL-834). Quality control of transcriptomics, metabolomics and lipidomics has a
   "Sample Quality" tab: for each sample the library size (counts only), the genes or features detected and the
   share of zero or missing values, a heat map of how closely the samples correlate, and a flag on samples whose correlation with
   the others is unusually low. The flag is only a hint: nothing is removed unless you choose samples and press the button; the
   removal is recorded, replays, takes the samples out of the design for every later step, and Revert undoes it. Transcriptomics
   quality control also has the duplicate-gene step (the row with the highest mean count is kept for a repeated gene ID, and the
   number resolved is shown) and a "Before and After" tab with PCA, RLE and density plots around each QC step. After the
   expression filter the tab keeps a result line with the number of genes kept of the total and why genes were removed.

 * DRAFT WORDING FOR THE OWNER (KIT-327, VAL-770 to VAL-775, VAL-778 to VAL-780). Normalisation, all omics: after a run
   that estimates unwanted factors, one figure shows the factors against your design: each factor's values by group, how
   strongly each factor follows your groups (with the detection limit where one was checked for the approach), and how
   strongly it follows every column of the design, such as batch or replicate number, beside the value expected by
   chance. The figure is in the RUV QC tab, in a file of its own (`ruv_factors_design.png`; one per assay in lipidomics
   and metabolomics), as one more row of the composite QC figure, in the results summary and in the report, which
   describes it in one paragraph. It describes the data and changes no result. A run that estimates no factor says so in
   the tab and has no such file, row or paragraph. With the row, the proteomics composite figure is taller, so the
   report draws the panels of its Figure 1 smaller.
 * DRAFT WORDING FOR THE OWNER (KIT-331, VAL-810). The analysis record now holds the residual degrees of freedom of the
   differential model (`da_residual_df`: samples, fitted values itemised by groups, unwanted-variation factors, batch and
   other terms, the level, and for a model with batch and factors the batch association of each factor), in all four
   omics, and the report states it with a warning when fewer than 4 remain; the design tab (formula as typed), the
   normalisation tab (planned count) and the differential tab show it too. A model that leaves no residual degree of
   freedom, in the samples or between the biological units of a design with technical replicates, or a design whose
   every group is one biological unit, is no longer refused when the differential analysis runs: the fold changes are
   reported, every statistic is missing and the warning says why (VAL-814). The technical replicates are never treated
   as independent samples. No test result of a model that was tested changes.

### Bug fixes

 * DRAFT WORDING FOR THE OWNER (KIT-356). A Spectronaut report now reaches the proteomics design step with its runs: the
   import names the run column `Run`, as the DIA-NN, FragPipe and MaxQuant imports do, where it kept `R.FileName` and the
   design step found no runs. No result changes for the other formats.
 * A STRING enrichment answer longer than 8,000,000 characters (one of
   106 MB was met on a large gene data set, above the store's 64 MiB row limit) is now saved in pieces and read back unchanged,
   instead of stopping the enrichment. The recorded identity of the answer is the same as before, and nothing in it is cut. In
   `integrationEnrichFactor()`, a data set whose enrichment or pathway download is refused no longer discards the others: it is
   listed in `skipped` with the reason and the refusal's class. When replaying again, a refused pathway download is that row's note. (KIT-357, VAL-859).
 * Integration enrichment against KEGG works again. KEGG changed the reply from which the
   release of its tables is read (it no longer has a "Release" line), so every KEGG download, and the whole enrichment of a
   factor with it, was refused. The release is now written as the entry counts and dates of KEGG's pathway and compound
   databases (for example "KEGG (pathway database: 588 entries as of 2026/12/04; compound database: 19710 entries as of
   2026/12/09)"); the old "Release" line is still read when present. A reply in neither form is refused with a plain message
   and no table is used. No result of an enrichment changes (ledger VAL-858). (KIT-352).

 * DRAFT WORDING FOR THE OWNER (KIT-339, KIT-342, KIT-343; with the KIT-340, 341, 344 and 345 entries around it, the
   interface fixes of the sepsis screen walks). Display and wording only; no result, threshold or default changes. Tables show
   p-values and adjusted p-values to three significant figures; the transcriptomics import speaks of genes; the packaged app
   accepts uploads up to 20 GB; the sidebar leaves only the opened page active; the import file chooser, the unrecognised-format
   notice and the statement of required files are corrected; "Missing values" reads "Missing or zero values"; help texts, pop-ups
   and logs no longer name internal objects, and say "expression" or "abundance" for the omic in question.
 * DRAFT WORDING FOR THE OWNER (KIT-340, VAL-833). Metabolomics and lipidomics screens: the QC "Current Data Summary" is read again
   after Finalize QC (it kept the counts from before filtering); the intensity-filter pop-up gives the count kept of the total, per
   assay; its result table is readable; the differential analysis pop-ups say "abundance" for lipidomics, metabolomics and
   proteomics and "expression" for transcriptomics; the pop-up after the export names heatmaps only for the omics that write them
   (lipidomics, metabolomics), and the heatmap note says the default heatmaps are saved with the results; long
   correlation-filter results wrap; the interactive volcano banner no longer names an assay the project may not have. The RUV
   statement that a factor is "associated with your groups" is made only above both the detection limit and the 95-in-100 value
   of the largest of k factors unrelated to the groups (display only). The sanitize-sample-names option has a help line (still
   on by default).
 * DRAFT WORDING FOR THE OWNER (KIT-345, VAL-835). Proteomics fixes from a screenshot review. On DIA with limpa, the
   differential analysis now refuses to run while a RUV design other than none is selected and the current data has no
   RUV-III result: when "Compute RUV-III Covariates" was never pressed, when the correlation filter was applied again
   after RUV, or in a session restored before RUV. The message says to press the button or choose No RUV; the button
   waits while the filter runs. The analysis computation is unchanged. While the organism boxes are untouched, the
   import takes the organism from the FASTA file when all entries name the same `OX=` taxon (this changes annotation and
   enrichment for such imports, correctly) and otherwise keeps Homo sapiens (9606) with a visible warning; the
   enrichment tab takes the mapped organism's taxon; an enrichment with no terms is shown as a warning. The DPC-Quant
   missing-values figure now colours its two stages. Smaller wording and display fixes: the limpa normalisation tab says
   the between-sample normalisation is the one chosen at protein QC, the UniProt annotation notice, the STRING-DB
   placeholder tab hidden, the reference-mapping summary, "Total proteins", the Glimma table showing each identifier
   once, a note when the accession cleanup changed nothing.

 * DRAFT WORDING FOR THE OWNER (KIT-333, VAL-820 items 2 and 3, VAL-825). PCA plots (all four omics) show the share of
   variance the component explains, worked out over the measured values only; with missing values the earlier
   figure was too large (a benchmark data set showed 102%), and the 100% cap added for it is removed. The components
   themselves are unchanged. Every volcano plot the app draws (proteomics, metabolomics, lipidomics, transcriptomics; static and
   interactive) now has -log10 of the raw p-value on its vertical axis; the colours, the significant calls and the
   threshold line still follow the adjusted p-value that decided significance (Benjamini-Hochberg by default, or
   Storey's q-value). Axis titles are drafts.
 * DRAFT WORDING FOR THE OWNER (KIT-329, VAL-790 to VAL-795). Proteomics: a report (DIA-NN or OpenSWATH style) whose protein groups read
   "1/sp|P37108|SRP14_HUMAN" can be imported with "Mixed species FASTA" ticked (the organisms are counted from the
   accessions) and its protein accessions are cleaned as for other reports. The volcano plot shows the raw p-value on
   its vertical axis, so strong proteins no longer pile up on one height. On the DIA and DIA with limpa routes the peptide totals in the filtering figures follow the proteins that a
   step removes; where one accession is shared by several groups, the peptide total is an upper bound, and the
   per-run peptide counts are carried forward unchanged from the last peptide step. Choosing the peptide intensity tab no longer raises an error before its fields exist.

 * DRAFT WORDING FOR THE OWNER (KIT-332). The scripted proteomics analysis now writes its interactive volcano plots
   (the `Interactive_Volcano_Plots` folder). Since March 2026 the writer stopped with an error whenever every plotted
   protein had counts, so the folder stayed empty; the app's own interactive volcano was not affected. No result or
   table changes.
 * DRAFT WORDING FOR THE OWNER (KIT-335, VAL-822). The lipidomics and metabolomics intensity filter now keeps a feature
   when, in at least one experimental group, fewer than the set share of that group's samples are below the intensity
   cutoff (50% by default; a sample with no value is not counted as below but still counts in its group's total),
   instead of counting all samples together. A feature present in one group only, for example cholesterol in the serum
   samples but not in the RPMI medium samples, is no longer removed for being low in exactly half of all samples; a
   feature low in every group is still removed. Only experimental groups count: groups named like "pool", "QC" or "blank",
   and samples without a group, are left out of the share, and a group where the feature has no value at all does not keep
   it. The Intensity Cutoff Percentile slider now starts at 1%, the value the shipped settings use (it started at 10%), so
   an untouched default is recorded as the default and no longer as "user_set". The two help lines beside the slider
   describe the new rule. Records made before this change replay with the earlier rule (marker intensity_filter_share).
 * DRAFT WORDING FOR THE OWNER (KIT-337, VAL-826). The design builder (all four omics) numbers the samples assigned to a
   group one after another from the starting number, so a group with replicates 1, 2, 3, 5, 6 (4 absent) is labelled 1
   to 5, and the blocking labels that follow from the replicate number are then wrong (sepsis S. aureus RNA, VAL-755).
   This is now flagged, not fixed: positional numbering stays the default and no number changes. When the selected
   sample names each end in a number after the same text (bare run ids such as 50476 count) and those numbers skip a
   value, Assign shows a warning that names the gap and the numbers given, with three remedies: the new box "Take the
   replicate numbers from the sample names" (off by default; each sample takes the number at the end of its own name,
   Sera_5 is replicate 5, and names that are not the same text followed by different numbers are refused with a
   message; bare run ids are refused, since a run id is not a replicate number); assigning the samples on each side of
   the gap in two steps with a starting number each; or importing a design that declares the numbers. No warning is
   shown when the numbers are consecutive or the names carry no trailing number. The later technical-replicate step
   still renumbers each group 1 to m (VAL-205), so a gap does not survive it. With the box off the numbering is as
   before, so designs numbered 1 to n in order are unchanged.
 * DRAFT WORDING FOR THE OWNER (KIT-324, VAL-716 to VAL-718). Proteins that UniProt does not annotate (for example
   RefSeq WP_ accessions) now take their gene name from the gene recorded for that accession in the project's FASTA
   file (one gene per accession; an accession with none stays blank), in the results tables, volcano labels and
   report, also when UniProt annotated none of the proteins (the saved UniProt annotation is not changed by this, and enrichment
   is still refused when UniProt gave nothing). Where UniProt annotated some proteins, or when a project is run again,
   enrichment by gene name (g:Profiler) now also uses the FASTA gene names of the proteins UniProt did not name, in
   its query and background; enrichment from UniProt's GO terms is unchanged. The Benjamini-Hochberg column
   (fdr_value_bh_adjustment) is now written beside fdr_qvalue in the DIA, DIA with limpa, LFQ and TMT results tables.
   study_parameters.txt states the quantity analysed (by route), the protein counts after QC and RUV and the
   accession clean-up counts of the run, no longer prints an empty RUV percentage search, and on the limpa route omits
   four settings sections of steps it does not run. The filtering-progress plot counts protein groups in its total,
   as the analysis record does.

 * DRAFT WORDING FOR THE OWNER (KIT-237 R2). Transcriptomics: the count table is now read in full when it is opened, so
   the file is released at once. Before, Windows kept the file locked while the application held the table, and a
   replaced file of the same name could not be read. The values are unchanged. Saving a design before any data are
   imported now shows the "no samples assigned" message instead of ending the session.
 * DRAFT WORDING FOR THE OWNER (KIT-326, VAL-754). Metabolomics and lipidomics import: a negative intensity no longer
   stops the import by default. It is set to missing, and the notice names the features and the number of values. The
   import offers the other choice, refusing the import, which now also names the features. The choice is recorded with the
   import's column mapping when the import names it, which every import from the screen does.
 * DRAFT WORDING FOR THE OWNER (KIT-326). Metabolomics: a metabolite table with the columns metabolite,
   metabolite_identification and is_internal_standard, then the runs (the layout of the sepsis data's extracted tables) is
   recognised at import and its columns are filled in. Its own `is_internal_standard` column now decides which rows are
   internal standards, so standards whose identification is "unknown" are used for normalisation and in the internal
   standards tab, and no longer appear as results. An assay of such a table without any flagged row, and tables without
   the column, keep the pattern.
 * DRAFT WORDING FOR THE OWNER (KIT-326). Metabolomics and lipidomics: the study parameters no longer show an internal
   error line for the RUV factors (records written before this change still show it), and the session summary reports
   the RUV-III k that was applied instead of "RUV skipped". Metabolomics: the
   differential abundance tables carry `estimate_status`, which says why a feature has no fold change (no measured value
   in a group); no estimate changes. The Duplicates tab states that only the ID column is checked.
 * DRAFT WORDING FOR THE OWNER (KIT-326). Transcriptomics: the volcano plot no longer draws fold-change lines, because
   significance is decided by the FDR alone; the calls are unchanged. Publishing results no longer reports the
   canonical-correlation files as missing when the RUV design that writes them was not used. For every omic, including
   proteomics, no empty `Pathway_enrichment_results_<omic>.xlsx` is written when there is no enrichment (a proteomics
   project without enrichment results no longer gets that workbook). The metabolomics and lipidomics
   composite QC figure shows the pre-normalisation RLE panel on its own scale and has no empty bands.
 * DRAFT WORDING FOR THE OWNER (KIT-344). Plot and diagnostics display, no computed value changes: the interactive
   transcriptomics volcano (and the metabolomics and lipidomics ones) label the axis "-log10 p-value" and "log2 fold change", show
   the adjusted p-value and one gene name column; the QC plot grids of metabolomics and lipidomics name the steps "Imported",
   "After intensity filter", "After duplicates", "Final" and are taller; a normalisation plot that is not there shows a plain note (not yet run, could not be drawn, not produced for
   this route, no assay in the row) instead of a broken image; the tab that showed PC1/PC2 box plots under the name "Density" is named for them; the first
   RLE panel of metabolomics and lipidomics (before normalisation) is drawn on log2 values, for display only (the data and the
   saved normalisation outputs are unchanged), and says so; the normalisation QC thumbnails are taller;
   the long RUV diagnostics scroll inside a box and the guide to reading the figures is a disclosure; the RUV QC tab shows one
   sentence, not empty panels, when no control-gene search was run; after Resolve the duplicate summary says what was resolved;
   long status lines wrap; the RUV "effect on comparisons" plot no longer cuts off a single mark.

## MultiScholaR 0.9.2 (2026-12-08)

### New features

 * With two or more omics selected on the home page, Integration is now
   selected automatically; it can be switched off, and an empty Integration screen does not block anything. (KIT-323, VAL-708).

 * DRAFT WORDING FOR THE OWNER (KIT-322, VAL-697 to VAL-700). A supplied control list written as in your import table (protein
   groups, accessions with an isoform number) is now matched against the table after the accession clean-up, in the quality
   filters, the RUV step, the removal of the controls from the differential abundance tables and the RUV diagnostics, for
   MaxQuant, FragPipe and Proteome Discoverer TMT data (DIA and DIA with limpa keep their protein groups and are unchanged).
   An accession listed only as a member of a group other than the one the clean-up kept is not matched, and is reported as such.
   A row into which the clean-up merged several groups is used as a control only if every one of those groups is in your list.
   The panel and the analysis record say how many entries were matched through the clean-up, how many were not found and why,
   and how many merged rows were left out. A run without a supplied list is unchanged. The exported
   `chooseBestProteinAccession()` for protein data now also stores two entries in the object's `args` when it rewrites the key
   (`protein_accession_key_map`, `protein_accession_key_delim`); the workflow's clean-up step removes them again unless a
   supplied list was carried through it.

 * DRAFT WORDING FOR THE OWNER (KIT-316, VAL-559, VAL-562). The normalisation tab shows diagnostics that describe your data
   before and after a correction for unwanted variation (RUV): how the batches are laid out against the groups, how much a
   declared batch explains, the patterns in the residuals and how far they overlap each group comparison, whether a pattern
   follows a recorded column, whether the supplied controls differ between groups, and after a run how the estimated factors
   sit against your groups and your batch and what the factors cost each comparison. They describe; no setting, default or limit reads them. Their values are kept in the analysis record.
   They appear in all four omics (proteomics, transcriptomics, lipidomics and metabolomics). In transcriptomics and DIA with limpa the pattern count
   can be too high: in simulated data with no hidden pattern it found a pattern in 41 % (transcriptomics) and 12 % (DIA with limpa)
   of runs instead of about 5 %, so read it as an upper bound; the screen says so.
   When MultiScholaR runs its steps inside the application (the start-up fallback, or `run_app()` started directly), the slower
   diagnostics (the patterns left after the groups, what they go with, and after a run the controls not used for the
   estimate) are no longer computed automatically, either when the normalisation tab opens or when a run finishes; select
   Compute. Compute is also offered when a diagnostic stopped at its time limit (DRAFT WORDING FOR THE OWNER, KIT-321).

 * DRAFT WORDING FOR THE OWNER (KIT-302, VAL-487, VAL-593, VAL-594). Proteome Discoverer TMT import now accepts a table of
   peptide-spectrum matches (the PSMs export) as well as a protein table. MultiScholaR recognises the PSMs table from its
   columns, shows how the matches would be combined and asks you to confirm before it does anything. The matches are combined
   into one value per protein and TMT channel: matches with a q-value above 0.01 (which you can change) or with no q-value,
   matches marked as rejected, matches that could belong to more than one protein, and spectra with matches to different
   proteins are left out; a match is used only if every channel has a measured value; the protein value is the sum of its
   matches. You can also leave out matches with a high isolation interference (50 % or 30 %). Each spectrum file is treated as
   its own experiment unless you supply a table that says which files belong together. The number of matches left out at every
   step is shown, saved with the project and written to the analysis record. The validation in the paper uses a separate,
   declared script for the same rule without the study-specific spike-in consistency step; the import here is checked against
   that script on a synthetic data set.

 * DRAFT WORDING FOR THE OWNER (KIT-314). The design builder accepts an optional batch for each sample, and, with test features on and a declared batch,
   the normalisation tab offers two further RUV choices: the batch alone in the model, and the estimate from all features with the
   batch in the model beside the groups. Nothing changes for a study that enters no batch or does not pick the new choices, and
   these two choices are never pre-selected (the pre-selection of lipidomics and metabolomics does change, see the next entries).

 * DRAFT WORDING FOR THE OWNER (KIT-319, VAL-596, VAL-601). Lipidomics and metabolomics: the intensity filter tab shows a note
   when the table's values look like concentrations rather than raw peak areas, since the filter's low-intensity rule
   removes compounds that are low compared with the rest of the table. Nothing is changed or removed.

 * DRAFT WORDING FOR THE OWNER (KIT-315, VAL-561). Lipidomics and metabolomics now offer the same RUV choices as the other
   omics, in the normalisation tab (the estimate from all features, from technical replicates, from your own control
   list and from controls chosen from the data, together with the Automatic and Manual settings of earlier versions).
   The estimate from all features is the pre-selected choice, as in proteomics and transcriptomics (VAL-643), so a default run is corrected;
   when the design declares technical replicates, the estimate from the technical replicates is pre-selected instead. "Skip RUV"
   stays in the list. When you have supplied a control list, the pre-selected choice is the RUV that uses your list.
   The test setting `MULTISCHOLAR_TEST_FEATURES=1` no longer changes this screen (the 0.9.1 notes said it shows only the RUV design choices); its remaining effect is to keep the application in the R process.

 * DRAFT WORDING FOR THE OWNER (KIT-312, VAL-547, VAL-553). Control features you supply for RUV are entered once, in the design
   tab, and are kept through the quality filters of every omic (the intensity filter in lipidomics and metabolomics, the
   expression filter in transcriptomics, the peptide and protein filters in proteomics), as long as they have a value in at
   least one sample (a gene whose counts do not vary is still removed), so that RUV can use them as controls. The
   normalisation tab shows how many were kept although they would otherwise have been removed (not in DIA with limpa,
   which has no quality filter that keeps them). After the RUV step the
   controls are removed from the tables that go to the differential analysis, the exports and the integration input in every
   omic: a control you supply is never tested. A control with missing values cannot serve as a control, and a listed internal
   standard that the ITSD normalisation removes is reported as removed as internal standard. No improvement of the results
   is claimed.

### Changes

 * DRAFT WORDING FOR THE OWNER. Classic proteomics, DIA with limpa, lipidomics and metabolomics: when the model has a
   batch term and no RUV factors, the standard error of each comparison is now exact for every feature (the comparison is fitted
   as a model coefficient), as it already is when RUV factors are in the model; transcriptomics already was. The standard errors can differ
   from the earlier approximate ones for features with missing values. A run with the design "none" and a covariate formula still uses the approximate
   step, and the record, the screen and the DIA limpa report say so. Records made before this change replay as recorded.

 * DRAFT WORDING FOR THE OWNER. When the check of the estimated factors against your groups stops a run, the help
   text now says that a stop does not mean RUV would harm your data and that every other option stays available. In
   transcriptomics, the stop for two groups with two factors applies only to designs with 3 samples per group; designs with 4 or
   more per group are not stopped by it.

 * DRAFT WORDING FOR THE OWNER. In lipidomics and metabolomics the estimate from all features, now pre-selected, carries
   the "Recommended" label, as in proteomics and transcriptomics; the label was hidden before.

 * DRAFT WORDING FOR THE OWNER. Lists of identifiers that you supply (for example RUV controls) now reach the analysis
   worker as saved tables, checked by a hash, so a long list is no longer refused for its length.

 * DRAFT WORDING FOR THE OWNER (KIT-318, VAL-597, VAL-643). Transcriptomics: the automatic and manual RUV step now estimates its
   unwanted-variation factors on upper-quartile-normalised counts by default, as the declared designs do, so the first factor no longer
   reproduces sequencing depth. You can choose the raw filtered counts of earlier versions in the normalisation tab. The
   differential-expression model is unchanged; its results on this path change because the factors change. Records made before this
   change that carry no mark of it replay as they were.

 * DRAFT WORDING FOR THE OWNER (KIT-302, OQ-6). A Proteome Discoverer protein table with the same protein on more than one row
   is now refused at import, with the number of proteins and an example, instead of stopping later with an R error at the
   design step. If the rows are peptides or peptide-spectrum matches, import the PSMs export instead.

 * DRAFT WORDING FOR THE OWNER (KIT-312, VAL-553). In transcriptomics, classic proteomics and DIA with limpa, the controls you supply are no
   longer tested for differential abundance and no longer enter the model's variance estimate: the results under
   "supplied controls" change. In every omic, a run with a supplied list is refused unless RUV uses that same list (the supplied
   controls approach), so any other approach is refused until you clear the list and run the quality control again (lipidomics
   and metabolomics also refuse skipping RUV). To use a list in a project made with 0.9.1, enter the list in the design tab and run the quality control again; other
   projects replay as recorded.

 * RUV option "Estimate from control features chosen from the data" (`first_pass_nulls`) is now described by its assumption
   (draft wording, the owner's): most features do not change between your groups, and the controls are the features that
   changed least in a first test of the groups, at most a declared share of them (`ruv_first_pass_control_share`, with a
   floor `ruv_first_pass_control_min`; declared parameters of a first-pass variant of each RUV declaration, not exposed in
   the application; the validation run of KIT-313 found no share that kept the results of the 75 percent rule, so the shipped
   share stays 75 percent, with a floor of 20 controls in classic proteomics, lipidomics and metabolomics). In transcriptomics the
   first-pass factors are now estimated by RUVSeq's RUVs with the groups as replicate sets (the other omics already used
   RUV-III), after the counted transcriptomics sets showed the earlier RUVg estimate following the groups. A new check
   compares all estimated factors together with the groups (their first canonical correlation) and records the value, with a
   warning where it is above what unrelated factors reach; it refuses only inside a calibrated domain: 29 limits (25 of the 27 combinations of samples per group, groups and
   number of factors) were accepted on simulated data, and no design is warned about by a limit of its own. Analysis records made before this change replay as recorded (the earlier 75 percent
   rule, RUVg in transcriptomics, with no check, no warning, no refusal and none of the new record fields, so that the
   products are the ones the earlier version wrote); a record made with this change replays with the check's bounds it
   recorded, never against the limits as they stand later; new records name the rule `first_pass_least_changed`
   (KIT-313; VAL-550, VAL-554, VAL-555, VAL-592).

## MultiScholaR 0.9.1 (2026-12-04), the first alpha for testing on real data

### New features

 * DIA (including DIA with limpa) now runs on Windows by the same routes as on Linux: the native precursor rollup with its exact
   long-double sum, and the fast Parquet writer, on Windows x86-64 (previously Windows refused the rollup). On Windows, the exact summing code sets the processor to extended precision (a 64-bit significand, the 80-bit arithmetic used on Linux) around each sum, checks that the setting took, stops with an error if it did not, and restores the previous setting afterwards. The guard verifies the setting, not the arithmetic. The eight threads observed in one probe run (seven of them DuckDB workers) and R's main thread in later runs were already at that precision; the guard has not been seen correcting a lowered setting.
   Windows: keep the project on a local NTFS disk. The writer publishes a table by a hard link, which USB drives, memory cards (FAT32, exFAT) and some network or synchronised folders may not allow. Keep the project folder path short, because the application's own folders add depth below it and a total path of 260 characters can stop a step; if a step stops with a message about the path, move the project to a folder with a shorter path or enable Windows long paths.
 * Multi-omics integration (MOFA2) is now part of the application: the Integration tile on the home page opens six tabs
   (Import, Sample Matching, Model, Results, Enrichment, Record) that combine two or more omics processed in the same
   project and saved for integration at their Summary tab. The installers include MOFA2 and the Python it uses. From R,
   the Model tab needs the Bioconductor package MOFA2, the R package reticulate and a Python with the module mofapy2
   (0.7.3 is the version tested); without them it says which one is missing and how to install it. Without
   RETICULATE_PYTHON, the first software check lets reticulate download and set up a Python of its own (about 50 MB,
   observed with reticulate 1.46.0), and a mofapy2 installed into the system Python is then not used. The Results tab
   now shows where the reported model ranks among the training seeds by the final value of MOFA2's training objective
   (the ELBO), how far it is below the highest and the range over the seeds. The test setting
   `MULTISCHOLAR_TEST_FEATURES=1` now shows only the RUV design choices. `options(MultiScholaR.integration_gui = FALSE)`
   hides the tabs. The Enrichment tab's defaults are confirmed decisions; the three organism settings say they default
   to human and can be changed for other species (KIT-240, KIT-267).

 * Integration: the Results tab and the integration report now state the limitations of the factor model, with this
   analysis's own numbers: how many biological samples the model has, beside what the package's simulations could and
   could not find with 20 and 60 samples; how missing values are treated; which data sets averaged several runs per
   sample, and why such averages can be too high for low-abundance features; that the model treats all samples as one
   group with normally distributed variation and takes one input per omic; what the check against the original
   analysis script covered; and which external enrichment services the analysis used, with their releases. The Model
   tab points to them after training, and its help for per-feature scaling now states the simulated pattern's size in
   numbers (KIT-239).

 * Reference mapping for individually sequenced strains (KIT-167; the application's panels and enrichment choice are behind the option
   `MultiScholaR.reference_mapping`, off by default until the tool's validation passes; the two exported functions can
   be called but are not yet validated): `mapStrainToReference()` maps a
   strain's proteins to their orthologues in one well-annotated reference of the same species by reciprocal best hits
   of DIAMOND v2.2.8 searches in both directions (repeat masking off, full extension, 80 % coverage of both sequences,
   e-value 1e-5, no identity floor by default; every status reported and counted; a strain protein takes a reference
   accession only when one-to-one). Four UniProt reference proteomes (release 2026_04, CC BY 4.0) ship with the
   package: E. coli K-12 MG1655, S. aureus NCTC 8325, K. pneumoniae MGH 78578 and S. pyogenes SF370 (STRING
   unavailable for SF370). `matchStrainGenesToProteins()` matches the strain's genes (locus tags) to its proteins from
   the GFF3 or GTF annotation without sequence search. Proteomics enrichment can use the orthologues' accessions, with
   the reference's own GO table, unmapped groups left out of the query lists and the background, and the counts of
   changed and unchanged features by mapped and unmapped; the integration features gain the mapping columns.

 * Integration enrichment (KEGG and Reactome, for metabolite and lipid data sets): besides the correlation-adjusted
   test (the default, unchanged) and the pre-ranked test, two more tests can be chosen: the correlation-adjusted test
   with negative correlations counted as zero, and a permutation test of the factor's values (PCGSE). The tab and every
   record show how each test behaved in a check on simulated data of the same kind (false calls and power; no lipid
   data were simulated), so the choice can be made on those figures. With a permutation result, the tab and the
   record's Methods state the smallest attainable p-value as an exact fraction (for example 1/1,001) and the smallest
   number of terms that can be called together at a 5 % false discovery rate, or that none can be called when that
   p-value is above 0.05 (VAL-115). Results of the default test are unchanged. The
   pre-ranked test now draws its random numbers with R's default generator whatever the session's setting; results in
   a session with default settings are unchanged (KIT-191).

 * Integration inputs record the unwanted factors a correction for unwanted variation (RUV) removed: where an omic
   applied RUV to a data set, saving its Summary writes one more file, `removed_<data set>.parquet`, beside the
   normalised and the corrected matrix (a basis of the difference between the two over the features measured in every
   run, checked against the correction's number of factors; contract v2, an addition that earlier versions read as
   before). An input saved earlier must be saved again at the omic's Summary step before the correlation-adjusted
   enrichment test can run with the adjustment for removed RUV factors (KIT-184).

 * Integration enrichment, an optional adjustment for removed RUV factors: the setting "Adjust for removed RUV factors"
   (`adjust_ruv_factors`), in the Enrichment tab and in `integrationEnrichFactor(overrides = )`, off unless chosen.
   Switched on, the correlation-adjusted tests (the default test and the form with negative correlations counted as
   zero) put the unwanted factors the RUV correction removed from the data set into their model (intercept, factor,
   removed factors), so a feature counts for what it shares with the factor beyond those factors; for a model trained
   on RUV-corrected values and features measured in every run this is identical to fitting that model to the corrected
   values. In a check on simulated data (12 biological samples, 2 removed factors) the adjusted test called sets with
   no link to what was tested, of the kinds the check decided on, in at most 5.4 % of cases (95 % interval of that
   largest figure 4.5 to 6.4 %; sets made only of the most variable features: up to 9.4 %, against 6.8 % without the
   adjustment; sets in which half the features truly followed the main factor, tested against an unrelated covariate:
   up to 8.6 %, against up to 7.0 %) and found more true terms than the test without it. In that check it did not
   protect sets of features that share unwanted variation when that variation follows the groups: such sets were called
   on the model's main factor in 8.1 to 29.6 % of cases with the adjustment, against 2.0 to 11.2 % without it and 1.6
   to 2.8 % had the true unwanted factors been known. No
   result changes unless the setting is switched on: every model, one trained on RUV-corrected values included, is
   tested as before on the values before RUV without the factors. Every result of a correlation-adjusted test now
   carries the line "Adjusted for removed RUV factors: yes (n factor(s))." or "... no." in the tab, in
   `integrationEnrichFactor()`'s summaries and in records. The adjusted test is refused when fewer than max(4, the
   smallest number of samples per feature) biological samples are left after one per removed factor, when the factor is
   a combination of the removed factors, and for a data set without usable removed factors. The pre-ranked test, the
   permutation test and STRING do not use the removed factors. A recorded result replays in the form it was saved in; a
   result recorded before this version replays without the adjustment (VAL-53, VAL-58, VAL-62, VAL-160, VAL-178;
   KIT-184).

### Fixes

 * The box for your own control list in the RUV design choices now takes one identifier per line, exactly as it appears in your data. Before, the box split what you typed at every comma, semicolon and space, so an identifier that holds spaces (for example the metabolite "Taurocholic acid") was cut into pieces and, in a mixed list, only the pieces that happened to match were used, without a warning. Spaces, commas and semicolons inside a line are now kept, empty lines are ignored, and a list typed on one line with commas is read as one identifier (which does not match your data and is refused with the existing message about unmatched controls). Lists given from a script and analyses saved earlier are not changed.
 * In the remove-then-test option of RUV (the legacy route), a feature that RUV-III-C cannot correct (it is measured in too few samples for the number of factors k, for example at k = 3) used to disappear from the tables without a word. It is now kept as a "not tested" row without p-value or q-value, counted in the log line and listed in the analysis record, in proteomics on every route and for lipidomics and metabolomics in the application; in DIA with limpa in correction mode, proteins left with too few degrees of freedom after RUV are likewise kept as not-tested rows; when the analysis is run from a script the list is returned with the results (a script makes no analysis record); no other feature's p-value or q-value changes. In proteomics, the analysis record of a manual RUV run in which you typed no k keeps "not set" on the requested-k row (you requested none), and the k that was applied (3, which the run uses when none is typed) is shown in the step's outcome. The control list box now says "one identifier per line, exactly as it appears in your data's identifier column. Spaces, commas and semicolons are part of the identifier.", shows how many identifiers it read from your list, and, when none of them is found in your data, the refusal tells you to put each identifier on its own line.
 * In the application, the remove-then-test analysis of lipidomics and metabolomics, which tests one comparison at a time, now does what the script entry points and proteomics already did, and what the notes above say it does: it accounts for the unwanted factors RUV removed in its degrees of freedom and variance estimate, refuses a model term outside RUV's replicate sets with the same message, and does not adjust a design with technical replicates (with a note). Before, this route ran the unadjusted test and left out the features RUV cannot correct. The p-values and q-values of these analyses therefore change when RUV was used in the remove-then-test option, except in designs with technical replicates, which are not adjusted (there only the not-tested rows are added); a feature that is tested has the same p-value and q-value in the application as from a script. The RUV step also keeps the list of features it could not correct when some sample or feature has no value, the exported protein differential abundance functions `protein_deAnalysisWrapperFunction` and `deAnalysisWrapperFunction` take the recorded correction and list those features, and the hint after a refusal about the control list is now separated from it by a full stop. On the differential abundance tab of proteomics, lipidomics and metabolomics, the line "Not tested (no value in a compared group)" no longer counts the features that RUV could not correct: they are counted on a second line, "Not tested (RUV could not correct them, because of missing values)", shown only when there are some; the two counts add up to the one count there was. In DIA with limpa in correction mode the second line reads "Not tested (too few degrees of freedom left after RUV)" instead.
 * Differential abundance after RUV correction, the opt-in remove-then-test option (legacy), including DIA with limpa in correction mode, where the excess is reduced but not removed and the application steers you to the default covariates mode:
   the test now accounts for the unwanted factors that were removed from each feature before testing, in its degrees of freedom and in its variance estimate. Before, it treated
   the corrected values as if nothing had been removed and reported too many differences (in simulations about 8 to 19 of 100 true non-differences with complete data, and more with missing values, at 5 expected, in designs of 6 to 12 samples).
   With 10 % or more missing values the option still reports about 6 to 7 in 100 of the features that truly do not differ (5 expected); the default, which puts the unwanted factors into the test itself, is better there.
   Features left with no residual degree of freedom are listed as not tested. Designs with technical replicates are not adjusted (a log note says so). The option is refused when the model has
   a term besides the groups that RUV did not take into account (for example a batch), with a message that points to the default. Results of earlier analyses are replayed as they were made.
   Tested on simulated data only.
   Projects normalised with the remove-then-test option before this version keep the earlier, unadjusted test if only the differential analysis is re-run; re-run the normalisation to apply the adjustment.
   For proteomics with 8 or more samples, the default (unwanted factors in the test itself) is better with many missing values; with 6 samples the two were similar or the earlier approach slightly better. For lipidomics and metabolomics the default is no RUV correction, and their option that puts the factors into the test can itself be over-optimistic in data with many samples and few features.

 * DIA and DIA with limpa: a study with long protein identifiers is no longer stopped by an internal size limit at the Q-value filter; results do not change.
 * DIA and DIA with limpa: a study is no longer refused above 10,000 protein groups. The limits are now 40,000 different entries in the
   Protein.Ids column (and 40,000 protein groups in the annotation steps) and 240,000 different peptide sequences, still 10,000 runs. They
   are the sizes verified on simulated data on Linux (16 GB runners) in 12 runs: "verified" means that every step from the Q-value filter
   to the protein rollup (IQ, or DPC for DIA with limpa), run in process, took at most 15 minutes and at most 6 GiB above R's start; the
   later steps at these sizes were shown to finish in a managed session, not timed in process. Not yet tested on Windows, on real DIA-NN
   reports, or under the desktop worker's memory and time limits. A study above a limit is refused with a sentence that says what is
   counted and the limit, and nothing from the step is saved. Times at these sizes, on the slower of the two runner processors: DIA's RUV step takes about
   13.5 minutes with the default approach (with 10% of values missing) and about 9 minutes with the approach of earlier versions; with
   DIA with limpa it takes about 3.5 minutes with the default approach and about 19 minutes with the approach of earlier versions,
   against the 30-minute limit per managed step. The peptide counts are recomputed once, after this change,
   the next time a step needs them; their values do not change (KIT-286, VAL-456).
 * DIA with limpa: a failed RUV-III covariates (or correction) request no longer lets the correlation step complete the normalisation tab or
   the differential analysis run on data without the RUV-III factors. The tab stays unfinished and the differential analysis refuses
   until the RUV-III step succeeds, you choose Skip RUV or you reset the normalisation. The normalisation tab's session export and the Summary's saves (Save Workflow Arguments with the integration input, report, session-state export) refuse too, with a message, and a failure after the RUV-III result is already in the table does not count as a failed request. Before, the correlation step had already completed the tab, so a failed
   request left the analysis open without the correction (KIT-306, VAL-498).
 * Correction for unwanted variation (RUV) with missing values: when some values are missing, the correction now works out the unwanted variation from a version of the table in which each missing value is replaced by a prediction made from the measured values, and the corrected table keeps these values missing. Before, missing values were treated as zero at that step, which distorted the estimate on log-scaled abundances. With missing values the proteomics correction now needs at least 5 samples and refuses smaller data sets with a message. Tables without missing values give the same result as before. Tested on simulated data only.
 * Lipidomics and metabolomics normalisation: when RUV was requested and the run stopped before its result was delivered (for
   example Manual with more unwanted factors than there are control features measured in every sample), the normalisation tab
   no longer counts the run as complete. The correlation filter (Apply and Skip), the session export and the differential
   abundance tab stay unavailable until a run succeeds, each with a notice saying why, and the stop is shown with what to
   change (fewer factors, more controls or another RUV option). The Summary's Save Workflow Arguments (which also writes the
   integration input), report and session-state export are refused too, with a message, until a run whose RUV result is
   delivered, or a Skip RUV run, succeeds (or the normalisation is reset); the data are not rolled back. Before, the tab
   showed the error but let the analysis go on to differential abundance, and to the Summary's saves, on uncorrected data.
   The classic DIA proteomics route already refused such a run without keeping its result (KIT-305, VAL-494,
   VAL-497).
 * On Windows, a second normalisation in one session no longer stops at "pending" when the project's folder path is long: the correlation filter's
   figures and table are now drawn in a short folder and copied into the project, as the other steps' are (before, the step stopped at "pending" after a short error message that
   named the over-long path, from a drawing path of 260 characters, which a project name of about 45 characters under the default temporary folder reaches).
 * Transcriptomics: the table under the interactive volcano, and the label that appears on hover, no longer show an empty
   GeneID column. The gene identifier was always shown in the first column ('gene').
 * Proteomics: when 'Run Normalization & RUV', the correlation filter ('Apply' or 'Skip') or, for DIA with limpa, the RUV-III
   covariates step fails, the red message now also shows the advice that follows the first line (for example 'choose a
   smaller k or a larger control set ...'), as it already did when the step ran in the background. For an error that has a
   cause, the message also gives the cause.
 * Summary: 'Copy to Publication Directory' and the report no longer present enrichment results that the current analysis
   did not make. Before, every enrichment table and plot in the project's pathway_enrichment folder was copied and shown,
   including those of an earlier enrichment (after the differential analysis was re-run, the table changed, a later
   enrichment found nothing for a direction, the enrichment was re-run after the last copy, or the project was reopened),
   next to the current differential-abundance results. Now only the current enrichment's files are copied and put in the
   enrichment workbook; the others stay on disk and the copy says how many were left out. For lipidomics, metabolomics and
   transcriptomics, which have no enrichment analysis in the application, no file of that folder is copied. The report asks
   for a new copy when the publication folder holds older enrichment results. Lipidomics and metabolomics: the report no
   longer states that a pathway enrichment analysis was performed; neither omic has one in the application, and the
   enrichment section appears only when the publication folder holds an enrichment file. `copyToResultsSummary()`
   called directly without its new `enrichment_files` argument (from a script) is unchanged. A project that already generated a report keeps its copy of the report template:
   delete `scripts/<omic>/<template>` to take the new one. No computed value changes (KIT-219).

 * Saving a design again with only the model formula changed now asks first and carries the change through: the
   differential analysis tab shows the new formula whenever it is opened, the earlier differential analysis is no
   longer offered by Copy, the Report or the Summary until it is run again, and the next run fits the new formula
   (proteomics, lipidomics, metabolomics; the transcriptomics analysis models the groups and the RUV factors from the
   design and does not use this formula, and says so). On the proteomics Import Existing Design, a change of the
   organism or its taxonomy id alone asks first, applies the new organism, sets the differential analysis and enrichment
   back, removes the earlier integration input, and the next differential analysis in the same application session
   fetches the protein annotation for the new organism; before this, enrichment kept using the earlier organism's annotation. A changed
   FASTA file is now noticed, whether the folder holds an ordinary FASTA file or a saved FASTA table, and replaces the
   earlier one (a new FASTA file that cannot be read refuses the import and keeps the earlier one); this also applies to every Import Existing Design into a project that already holds a FASTA table
   (before, the older table was used while the new file was recorded as the project's input). Where Accession Cleanup
   had been applied with the earlier file, the Save asks and goes back to the step before it (DIA: the IQ protein
   rollup; label-free and TMT: the design; DIA with limpa: Log2 Matrix), and the cleanup and the later steps are applied
   again. (KIT-277)

 * DIA with limpa: what the normalisation tab, the analysis record, the study parameters, the session file and the report
   say about RUV now agrees with what the differential analysis uses. Applying the
   correlation filter again after the RUV step no longer leaves the earlier RUV step in the record and the report, and the
   RUV tab shows nothing from it; and "Skip RUV" pressed after a RUV covariates or correction run now takes the RUV result
   out of the analysis, as the tab said it did (before, the next differential analysis still used the factors or the
   corrected matrix); a differential analysis or enrichment made with it is to be run again. No number any step computes
   changed; after "Skip RUV" the next differential analysis now reads the table without RUV, as the tab said. The record
   lists the steps that produced the current table: running one RUV mode after the other removes the first from the record
   (its saved result stays in the project). A session file saved after a RUV run and reopened through the Differential Analysis tab's "Load session" no longer brings the earlier RUV run's optimisation results back (into the project folder, the study parameters and the session file) when "Save Workflow Arguments" is pressed after "Skip RUV". A project saved by an earlier build that holds a superseded RUV step keeps it
   in its record until the correlation filter is applied again, a differential analysis is run with settings other than
   the last ones used on that table, or the normalisation is reset. The same rule for label-free, TMT and DIA and for
   Quality Control follows separately. This route is new in 0.9 (tag v0.9.0 and later). (KIT-276)
 * Label-free, TMT and DIA: the analysis record, the study parameters and the report now list only the steps that produced
   the table the analysis used. Pressing 'Run Normalization & RUV' again (in another mode,
   or after the correlation filter) no longer leaves the earlier run, or a correlation filter that is no longer applied,
   in the record; the earlier run's result stays in the project and runs again from it when pressed. As a consequence,
   Quality Control's Revert no longer goes back to an earlier normalisation run in another mode: it goes back to the
   quality-control table. A Quality Control step that is already applied to the table can no longer be applied a second
   time on top of its own result: it is refused with a message that says to press Revert until the step before it is
   current and apply it and the later steps again (before, the second application changed the table while the record
   showed one application, and a replay of that record differed without saying so); the message at a normalised table
   says the same. A record that lists two normalisation runs now replays both from the table the first one read (before,
   the second run was applied to the first run's result). No number any step computes changed. A project saved by an
   earlier build keeps a superseded step in its record until normalisation or an earlier step is run again, or Reset; a
   differential analysis run with other settings also removes it, unless the correlation filter is the last step
   applied. (KIT-279)
 * Proteomics reports: the description of panels d to f of Figure 1 (QC metrics across normalisation stages) was
   wrong. The panels are not distributions of protein intensities per sample: they are box plots of the samples' scores
   on principal components 1 and 2 by group, the same scores that the principal component analysis panels plot as
   points. The reports of all four routes (DIA, DIA with limpa, label-free, TMT) now say so, and say what the box, the
   whiskers and the notches show (the notches are a rough guide for comparing medians and are not readable with fewer
   than about ten samples per group). The PCA bullet now says which proteins the analysis uses. The Methods sentence
   says "box plots of the principal component scores". The lipidomics and metabolomics reports describe their own box
   plots (a separate analysis of every lipid or metabolite with at least two values). The figure itself is unchanged.
   A project that has already generated a report keeps the report template it copied then, with the earlier wording:
   delete `scripts/<omic>/<template>.rmd` (`proteomics`, `lipidomics` or `metabolomics`) in the project folder to
   receive the corrected text at the next report. The proteomics wording is new to 0.9 (it replaced a correct
   paragraph of the earlier version); the lipidomics and metabolomics bullet dates from earlier versions. (KIT-272)
 * Differential abundance (all omics that compute q-values): when Storey's q-values cannot be computed for a comparison and
   Benjamini-Hochberg values are used, the notice on the tab (now also for lipidomics and metabolomics, which showed none)
   names the comparisons, and the report and the analysis record say these values are more conservative than Storey's
   q-values and not on the same scale as the other comparisons (for lipidomics and metabolomics once their analysis record
   names the method per comparison, KIT-242) (KIT-268). No q-value, p-value or significance call changes.
 * Transcriptomics: 'Run RUVIII Export' is refused when no correction for unwanted variation was applied to the analysis
   (the RUV design none, or a design whose number of factors is 0). Until now the export was accepted with k = 0: the
   analysis record and the study parameters listed it, and the report said that RUVIII had been applied with the RUVs
   inferred negative controls, beside its statement that no correction was applied. In that state the integration export
   is the TMM logCPM, and it still is. Such an export is no longer listed in the record or the report. A project saved
   by an earlier build that holds one reads as never exported: press Save again so that the record is rewritten (a
   report that was generated before keeps its older template text). Replaying a record that lists such an export skips
   it and says so. The differential expression results and the integration files are unchanged. (KIT-274)
 * Lipidomics, metabolomics and transcriptomics normalisation, installed application: 'Run Normalization Pipeline' is
   greyed out and says a step is still running while another step of the same analysis runs, for example the
   quality-control figures drawn when the lipidomics or metabolomics tab opens. Before, a press made while those
   figures were drawn (often the first press after opening the tab) was refused with "A step is still running..."
   although the button looked ready. In transcriptomics, a press made while any of its steps ran was refused the same
   way. This came in with the 0.9 development builds after v0.9.0. No result changes (KIT-261).
 * Integration: the draft Methods paragraph (report, study parameters, Record tab) now states, for scaling each
   feature, what the package's simulations showed, in the same words as the Model tab's help: at 20 samples with about
   a fifth of the values missing, mostly low ones, the pattern was recovered closely in 26 rather than 12 of 30
   simulated data sets; without missing values the difference could not be told from none (29 rather than 26 of 30),
   and with 60 samples the pattern was recovered closely in 30 of 30 either way. It no longer calls the pattern weak or
   says the scaling otherwise made no difference. Reports and study parameters already saved are not changed; saving
   the record again writes the corrected sentence (KIT-246).
 * Proteomics: the study-parameters file (`study_parameters.txt`) no longer lists metabolomics or transcriptomics
   settings. Every proteomics project copies the package's whole configuration file, so the file listed its
   metabolomics intensity-filter settings although no proteomics step uses them: twice in 0.9.0, once in the
   earlier releases that carried these settings (since November 2025). Only the printed file changes; analyses,
   results and stored records do not. `createWorkflowArgsFromConfig()` gains `omic_type`; scripts that do not pass
   it get the same file as before (KIT-263).
 * Transcriptomics report and analysis record: a RUVIII integration export made before the normalisation was run again
   (with another k, or without RUV) is no longer described as part of the analysis. Before, the report still said
   RUVIII had been applied, gave the earlier export's k and showed its figure, next to the current run's description (a
   different k, or a caption saying no correction had been applied). The earlier export's figure is now removed when
   you run the normalisation again, so the results package no longer carries it. In a project whose normalisation was
   run again with an earlier version, that figure stays, and Copy still delivers it, until the normalisation is run
   again; a report made from such a project's earlier copy of the report template
   (`scripts/transcriptomics/transcriptomics_report.rmd`) still shows it until then. A report of an analysis saved
   with an earlier version keeps the earlier statement until Save Workflow Arguments is pressed again. No result
   changes: with RUV applied the integration input already refused such an export. This came with the 0.9 development
   builds and is in 0.9.0 (KIT-264).
 * Proteomics import with 'Mixed species FASTA' ticked: when no organism window can be shown, the import no longer keeps
   the organism typed in the form without saying so. If no organism in the FASTA file can be matched to the search
   results' proteins, a notice now says which organism will be used and how to change it. If the organisms in the
   FASTA file cannot be counted, the search results have no protein column, or the FASTA file cannot be read or
   processed, the import is stopped with a message saying what failed and what to do. It is also stopped when none of
   the proteins in the search results could be found in the FASTA file. Before, these imports finished with the
   form's organism (Homo sapiens by default), which then set the UniProt annotation, the Taxon ID in the study
   parameters and the enrichment organism. The organism window now says that only the selected organism is looked up
   in UniProt and tested for enrichment. No result of an import that completes changes (KIT-265).
 * Proteomics, DIA with limpa: the table written by the correlation filter, and the results package's copy of it, no
   longer carry the name of an RUV-normalised table. The table is the protein table before any RUV step (RUV-III
   factors, when used, are computed after the filter; the Skip mode computes none), but it was stored as
   `ruv_normalised_results_cln_with_replicates.tsv` and delivered as `Publication_tables/RUV_normalised_results.tsv`; it
   is now stored as `normalised_results_cln_with_replicates.tsv` and delivered as `normalised_results.tsv`, as on the
   other proteomics routes when RUV did not correct the table. "Normalised" here means "before RUV": with the default
   limpa setting (no between-sample normalisation) the table holds the quantified values as they are, and a
   between-sample normalisation was applied only if one was chosen. The values are unchanged. In the RUV correction
   mode the delivered `normalised_results.tsv` is the uncorrected table, and the matrix the differential analysis used
   (RUV-III's corrected matrix) is not delivered in the results package; in the factors-as-covariates mode the
   factors' design columns are not delivered either; both stay as before. Projects saved by an earlier build need no
   re-run: Copy delivers the table they hold as `normalised_results.tsv` and the session export works; the old file
   name stays in their protein QC folder until the normalisation or the correlation filter is run again. This route is
   new in 0.9 (tag v0.9.0 and later). (KIT-271)
 * DIA with limpa: the report now has its Figure 1. The Results text of the limpa report described four quality-control
   views at each stage of processing, but this route never built the combined figure, so the report showed none; Copy to
   Results Summary said the files were copied, but Figure 1 was not among them (the copy's log listed it as missing). The
   figure is now built after the normalisation step (two stages), again with two stages when the sample-correlation
   filter is re-applied after the RUV step, and after the RUV step when RUV was applied (three stages; with no factor
   found the two-stage figure stays); in the RUV-covariates mode its right-hand column shows the RUV-III-adjusted matrix
   after the sample-correlation filter and is labelled as drawn for quality control only, because the analysis used the
   quantified matrix with the RUV-III factors as covariates. On this route the tab's first column of quality-control
   figures had been drawn from a later table (or not at all); it is now drawn from the DPC-Quant output. A project saved
   with an earlier version has no Figure 1 until a step that builds it is run again (a normalisation press on the current
   table, a RUV step that applied RUV, or the correlation filter re-applied after the RUV step); until then its report
   still describes a figure it does not have. Its first Figure 1 shows a note in the first column unless that step is a
   normalisation press, which draws the column from the DPC-Quant output. No number or result changes. This was so in the first 0.9 release (v0.9.0). (KIT-266)
 * Lipidomics and metabolomics with two or more assays (for example positive and negative mode): the sample-correlation
   filter now judges each sample within each assay. A sample whose correlation with its replicates is below the threshold
   in one assay only has its values in that assay set to missing; it stays in the analysis of the other assays and leaves
   the study only when no assay keeps a value for it. Features of that assay that met the minimum number of values per
   group may then have fewer; they are tested on the values that remain. Before, such a sample left the study but its
   values stayed in the other assays, so the lipidomics differential analysis stopped with a message naming the other
   assay, the metabolomics one stopped on Windows, macOS and when the application runs without its background worker, and
   otherwise ran without the sample in every assay. The version on `main` analysed every assay without the sample;
   results in the assays where the sample passed now include it. The normalisation tab, the analysis record, the study
   parameters and the report name each sample set missing, with the assay; the normalisation tab also names each sample
   removed because no assay kept a value for it. When every sample of a group is set missing in one assay, the same
   places say that comparisons with that group were not tested in that assay (the differential-analysis tables still
   list that assay's rows for those comparisons, without a result). Older analysis records replay as they were computed. The
   differential-analysis heatmaps leave out a sample with no value in the assays shown; in the view that combines assays,
   the cells of a sample set missing in one assay are drawn at the feature's average. Limits: in an RUV-corrected data
   set holding a sample set missing in it, the integration's removed RUV factors cannot be determined, so the optional
   adjustment for them is unavailable there; the integration model still counts such a sample as measured in that data
   set (in the data set's sample count, and it is kept when the option to keep only samples measured in every data set
   is chosen). After RUV, the sample-correlation filter rarely fails a single anomalous sample: RUV takes a deviation confined to
   one sample into one of its factors and moves that sample's corrected values to its group's average, so that it
   then correlates well with its replicates. The filter can still act when RUV is skipped or removes no factor, or
   when the deviating samples and the other unwanted variation together need more factors than RUV removes. With the
   RUV factors in the model (the declared RUV design), such a sample is in effect left out of that assay's test. On
   the legacy RUV-III-C route it stays in the test as if it were a genuine replicate, and the differential analysis
   can then report differences that are not there; how often is not yet known (derived, not measured; to be measured
   before the release, KIT-275; VAL-330). (KIT-255)
 * The list of additional settings in the study-parameters file (`study_parameters.txt`) was empty, without any message,
   whenever the file was written without an analysis record, because a setting with several numbers (the shipped
   `plotRle yaxis_limit = -3,3`, or the RUV control features of lipidomics and metabolomics) could not be listed; the
   exported `createStudyParametersFile()` stopped on the shipped configuration for the same reason. Settings with
   several values are now listed as comma-separated values in full (`Yaxis Limit: -3, 3`; a text setting of six or more
   values is no longer cut after five; a named setting such as the RUV control features is printed as `name=value`, one
   per feature, as in the analysis record), and a listing that still fails now says so in the file. Inside the application
   the file is written from the analysis record and was not affected unless the record could not be built. This was so
   in `main` and the published release 0.3.6.3. Only the printed file changes; analyses and results do not (KIT-269).
 * Proteomics, DIA with limpa: the results package now holds what the differential analysis used. With RUV-III in the
   correction mode, the corrected matrix the analysis fitted is delivered as `Publication_tables/ruv_corrected_results.tsv`
   (until now only the table before correction was delivered, so the package did not hold the analysed matrix as a table).
   With RUV-III factors as covariates (the default), the design with the factors W1 to Wk that the model contained is
   delivered as `Study_report/design_matrix_with_ruv_factors.tab`. The matrix that the covariates mode draws for quality
   control only is not delivered, because the analysis did not use it. The tables are written from the project's current
   differential analysis when Copy runs, so projects from earlier builds receive them at their next Copy without a re-run,
   and nothing is delivered when no differential analysis has been run or when it is not current. The quantification's
   per-protein, per-sample standard errors and which values were imputed are also inputs of the model (in limpa 1.4.2 the
   standard errors enter as a predictor of the precision trend and the observation counts flag imputed values for the
   residual degrees-of-freedom correction; a reproduction also needs the technical-replicate block, the contrasts and the
   eBayes settings); the standard errors and counts are in the session archive delivered with the package
   (`filtered_session.msdia.tar`, readable by MultiScholaR), not as tables. This route is new in 0.9. (KIT-273)
 * Proteomics, normalisation QC: the Pearson correlation histogram now shows every within-group sample pair. Before,
   a bar holding more than 4 pairs was left out of the figure, the composite QC figure, its copy in the results
   package and the report, without a note. In larger or very consistent studies most pairs could be missing, leaving
   mainly the lowest correlations visible (since 2024; KIT-259).
 * Proteomics: when 'Color by' leaves no two samples in one group, the correlation histogram says so instead of
   stopping with an error (KIT-259).
 * Lipidomics and metabolomics, normalisation QC: the Pearson correlation histogram now shows within-group
   correlations below 0; before, they were left out without a note. Its axis labels read as plain numbers when the lowest correlation is
   negative (a draft build printed them in scientific notation for some ranges). The histogram also says how many sample pairs
   have no correlation and are not shown (KIT-259).
 * Proteomics, normalisation: a QC figure that cannot be drawn no longer leaves the normalisation saved but
   unfinished, with every later step refused. The step completes, a warning names the figure, and the figure is
   replaced by a note giving the reason in the tab, the composite QC figure and the report. The report names the
   Figure 1 panels that the normalisation run replaced. The DIA-with-limpa RUV covariates step and, on the installed application, a
   pre-normalisation figure redrawn because the input changed show the same warning, and the covariates step's
   canonical-correlation figure is covered too; only tab entry and a 'Color by' or 'Shape by' change show the note
   without a warning. This came in with the 0.9 development builds. In earlier
   releases a post-normalisation figure that could not be drawn stopped the step before saving, and an RUV-corrected
   figure that could not be drawn was skipped, leaving the earlier run's file in place (KIT-259).
 * Reports (lipidomics, metabolomics; the same corrections in the proteomics reports): the report no longer prints
   conclusions it did not compute (KIT-236; the owner's decision VAL-245). The
   quality-control figure text describes the four views and the stages that were run, without panel letters, and draws
   no conclusion; Comments and Opinions are fields for the analyst instead of fixed statements such as 'All samples
   passed initial QC criteria', with, where the analysis record holds them, the features remaining after each step and
   how many of the samples given to the sample-correlation filter it kept. The Methods no longer describe an integration
   step or a cross-assay check that do not exist; they describe zeros as they were handled, name the comparisons of the
   contrast table instead of 'each pair of experimental groups' and any comparison whose test could not be computed,
   name the matrix and model that were tested (under the declared RUV design, the uncorrected values with each assay's
   RUV factors in the model), state the Benjamini-Hochberg fallback of the q-values (per comparison where the record
   names it), say when a fold-change threshold was tested with TREAT, that its p-values are TREAT's, and include it in
   the definition of a significant feature and in the count and volcano sentences, say when technical replicates were
   modelled as a block, say 'No between-sample normalisation was applied.' or that the method is not recorded instead
   of naming a method, and name the MultiScholaR version. The DA settings block the application writes ('Differential
   Expression UI Parameters', the only name any writer has used) is now read: the report looked for a block under a
   name that is never written, so the TREAT sentence never printed, and a DIA report (DIA-NN, DIA with limpa) without an
   analysis record now prints the q-value threshold the user set instead of a fixed 0.05. 'SOP xxx' and the sample-identification
   placeholders are fields for the analyst. The sample details count the analysed samples and the technical
   replicates the design declares (before, 'no technical replicates' was printed whatever the design). The report names
   the results table the application writes (`DA_results_<omic>.xlsx`), and the quality-control, count and volcano
   figures only when they exist (no 'Warning: ... not found' line for these figures); the count sentence reads the table
   Copy writes (`da_<omic>_num_sig_de_molecules.tab`) and states the counts per comparison and assay. Proteomics: the
   technical-replicate sentence, the Benjamini-Hochberg fallback, the TREAT sentence and its p-values, the block clause
   and 'none' as above; the DIA-with-limpa report no longer says technical replicates were averaged (the application
   never averages them). Not yet changed (they wait for KIT-242): the sentence naming the between-sample normalisation
   method applied, the internal-standard sentence and the method named in the Figure 1 caption. A project keeps the
   copy of the report template made at its first report; projects that generated a report before this version keep the
   earlier text unless that copy (`scripts/<omic>/<template>.rmd`) is removed.
 * Lipidomics and metabolomics: 'Skip Filtering & Proceed to DE' pressed after the correlation filter was applied now
   uses every sample, as the tab says, and applying the filter again filters the table the normalisation produced
   (RUV-corrected when RUV was applied) instead of the already filtered one. Before, in development builds from 31
   October 2026, after Apply and then Skip, the differential analysis, the exported normalised session, the
   integration input, the study parameters and the analysis record used or named the filtered table (with two or more
   lipidomics assays, when the filter had removed a sample from only some of them, the differential analysis instead
   stopped with a message), while the tab reported that no sample was removed and the final PCA showed every sample.
   And applying the filter again could not bring back samples that an earlier, higher threshold had removed, while
   the analysis record named only the last threshold. With more than one assay, applying it again, even at the same
   threshold, could remove further samples. A differential analysis run between Apply and Skip must now be run again
   (the Summary asks for it). In earlier releases the analysis after Skip used every sample, but the tab's summary
   and final PCA still showed the samples the filter had removed; they now show every sample. Analysis records made
   by the development builds replay as recorded. When the filter was applied and then skipped, the replay reproduces
   the analysis that was run and states the samples the filter left out; when it was applied more than once, the
   replay states that only the last threshold was recorded, so its samples may differ from the analysis that was run.
   (KIT-254)

 * Proteomics: skipping the correlation filter is now recorded as a skip in the analysis record and in the study
   parameters ('pearson-skip', skipped = TRUE), and a replay of the record keeps every sample, as the run did. Before, a
   skip with no filter applied before it made the record impossible to replay, and a skip after an applied filter was
   recorded, and listed in the study parameters, as the filter at its threshold (a replay then removed the samples the
   filter had removed, so its differential abundance results differed from the reported ones). Results of the analysis
   itself did not change. Records made before this version are replayed as the skips they were (KIT-248).
 * Proteomics, Protein Replicate Filter: one click is handled once. Before, the installed application showed 'A
   protein replicate filter action is already running' at every Apply although the step ran once, and a refusal was
   shown twice (KIT-251).
 * Every omic: when a step run by the application's worker ends without an error of its own (the application's
   memory limit for one step, the time limit for one step, a process that stopped or could not start, a table that
   changed while the step ran, a result whose files could not be written, an internal check), the message now says
   in plain words what happened, whether the step's result was saved, and what to do; before, it showed an
   internal code such as 'managed action ended: memory_guard'.
   (KIT-252).
 * Every omic: when a step run by the application's worker produced a result larger than the 8 MiB it can hand back to the
   application, the message now says so, and that running it again on the same data gives the same result. Before, it
   said the step's process had stopped (for example, the computer ran out of memory) and asked you to press the button
   again, which could not help. (KIT-290).

 * Proteomics import with 'Mixed species FASTA': when the 'Select Primary Organism' window appears, the import now
   finishes only when an organism is confirmed there; Cancel clears the import and says so, and the data must be
   imported again. Before, the import counted as finished before the
   choice, and Cancel kept the organism in the (disabled) form, Homo sapiens by default, without a message; protein
   annotation, the enrichment's organism and the study parameters then used that organism. A second import after Cancel
   with the option unticked no longer leaves the 'Processing Data' window open (KIT-250).

 * Proteomics, DIA with limpa (chosen at the DIA-NN import; not the default route): after the correlation filter,
   pressing 'Run Normalization & RUV' again now keeps the table the first press started from, as it already did after
   the RUV covariates and as the other proteomics routes already do. Before, the correlation filter's result became
   the starting table: re-applying the filter at a lower threshold could not bring back samples a higher threshold had
   removed (the analysis record named the lower threshold), skipping the filter kept those samples removed while
   recording it as skipped, and 'Reset to Pre-Normalization' either changed nothing or, once the filter had been
   applied again with a different result or skipped, refused with a reason that did not apply. At the same or a higher
   threshold the samples kept were already the same. Pressing 'Run Normalization & RUV' before DPC Quantification now
   refuses with a message saying which Quality Control steps to apply first; before, it was accepted and the
   correlation filter and RUV covariates then failed with messages that did not say why (KIT-244).

 * 'Push to GitHub' (Summary tab, every omic) is no longer offered in the installed application, where it could not
   work: it needs a git program, which the installed application does not have on Windows, and a
   `<project id>.Rproj` file, which the application never creates. The Summary tab says what to do instead, and that
   the project's scripts folder holds copies of the input files and analysis data. In R (outside the installed
   application) the panel and `pushProjectToGithub()` are unchanged apart from the fix below (KIT-245).
 * 'Push to GitHub' (`pushProjectToGithub()`): the Project ID is now checked before anything is staged (letters,
   digits, '.', '-' and '_' only, not ending in '.', not a Windows device name); an ID that climbed out of R's
   temporary folder (such as `../../../../Documents`) could make it delete that folder.
   It checks for the git program (2.31 or later) and that no file is over GitHub's 100 MB limit before it creates the
   repository on GitHub, never writes the token to a file (git receives it only for the push), and removes its
   temporary copy whatever the outcome. A failure GitHub reports after the creation still leaves the new repository
   empty, and the message names it. The push sends the omic's scripts folder `scripts/<omic>/` as it is: the design
   and contrast tables, `study_parameters.txt`, `analysis_record.json` and any exported session state; for
   lipidomics, metabolomics and transcriptomics `import_sources/` (exact copies of the input files) and the imported
   tables; for proteomics the session archive (`filtered_session_*.msdia.tar`), its `.RDS` files,
   `peptide-checkpoints/` and `reference_mapping/inputs/`. The repository is created private in the GitHub
   organisation you name; private means visible to that organisation's owners and to the members its settings allow
   (KIT-245).
 * Design builder, every omic: the technical-replicate list is emptied after each successful 'Assign Technical
   Replicates'. Before, in every earlier release with the design builder, it kept the runs just marked; adding the
   next sample's runs and pressing Assign made two biological samples one, with no warning. To add runs to a sample
   already marked, select all of its runs again together with the new ones; runs selected on their own become a
   separate sample. A refused Assign keeps the selection. (KIT-256)

 * Normalisation, every omic: each run now first removes the earlier run's files that depend on RUV (and, in
   proteomics, the earlier normalised table), and writes again those it makes. Before, Copy and the report could
   deliver files from an earlier, different normalisation:
   - proteomics' Copy delivered an earlier run's RUV-normalised abundance table as `RUV_normalised_results.tsv` after a
     later run without RUV (in every earlier release), while the analysis used another table;
   - transcriptomics' report showed the canonical-correlation panels of an earlier RUV grid after a declared RUV
     design;
   - lipidomics' and metabolomics' Copy collected earlier RUV-corrected QC figures.

   A file that cannot be removed (for example, open in another program) stops the run before the normalisation is
   computed. If a proteomics normalisation or correlation filter stops after it has started (for example, a manual k
   larger than the data allow), the analysis is unchanged but its RUV figures and normalised table are no longer in
   the project, and the error notice says so: apply or skip the correlation filter again to write the table, and run
   the normalisation again for the figures, before Copy. On DIA with limpa, pressing "Run Normalization & RUV" again
   on the correlation's or the RUV covariates' result keeps that result's files. Projects normalised before this
   release keep such files until the normalisation is run again. (KIT-257)
 * Proteomics differential analysis (DIA, label-free and TMT on the default route, the scripted wrappers, and the
   older `differentialAbundanceAnalysis()` on lipidomics and metabolomics objects): when Storey's q-value cannot be
   computed for a comparison, the q-value column now holds the Benjamini-Hochberg adjusted p-values, as the warning and
   the analysis record already said. Before, the column was left empty for every protein of that comparison, so nothing
   was reported significant, the volcano plot showed no protein and the interactive volcano was replaced by a 'not
   available' note, and the comparison had no proteins for enrichment. This happens when no p-value in the comparison
   reaches 0.95. That is likely when only a few tens of proteins or fewer are unchanged, for example in a small protein
   table or in a comparison in which nearly every protein changes strongly; it can also happen in a larger table when
   the unchanged proteins' p-values are not spread evenly between 0 and 1 (for example after an uncorrected shift
   between the groups).
   Comparisons whose q-values could be computed are unchanged. DIA with limpa, lipidomics and metabolomics in the
   application, and transcriptomics were not affected. Analyses recorded before this change now replay with the
   Benjamini-Hochberg values their record names, so for those comparisons a replay differs from the results saved
   before this change (significant counts, plots, enrichment and report numbers included) (KIT-249).
 * Every omic: saving the design again (Save Design or Import Existing Design) after Quality Control or normalisation
   now compares it with the design it replaces. When the design table changes (samples, groups, technical replicates,
   factors or batch) or the data table the user is asked first; on Save the earlier Quality Control, normalisation and later results are set aside, the omic's earlier
   integration input (its folder and the file beside it) is removed, and a notice says so. A change of the
   comparisons only keeps every later step (the differential analysis is to be run again). 'Run Normalization' pressed
   after that and before Quality Control is applied again still runs, as on a new project, but no longer silently:
   Quality Control shows as not done, proteomics warns on entering Normalisation and no longer says the run uses the
   current quality-control result, and the analysis record lists only what was run. Before, saving the design again
   set nothing aside: 'Run Normalization' pressed after it normalised the new design's table without the Quality
   Control steps, while the Quality Control tab still showed complete and the analysis record listed the earlier
   design's steps; and 'Reset to Pre-Normalization' could make the previous design's table current again
   (proteomics: the previous design's Protein Replicate Filter table, or on DIA with limpa its Peptide Count Filter
   table; lipidomics, metabolomics, transcriptomics: the table the last normalisation started from), and the next
   normalisation, correlation filter and differential analysis then ran on the previous design's samples and groups
   with the new design's comparisons, with no message. Lipidomics, metabolomics and transcriptomics Reset now brings
   back the starting table only while it is current. The message for a design whose technical replicates collide
   (KIT-222) now says to apply Quality Control again after saving the corrected design. A refused 'Save Workflow
   Arguments' now also removes the omic's earlier integration file beside its folder (KIT-247).
 * Proteomics: a project's session file can be opened again after the enrichment analysis. Before, 'Export Filtered
   Data Session' refused after enrichment with an untrue message, the session file the Summary wrote after enrichment
   could not be opened by 'Load Filtered Session', and no session file from a session that had run enrichment could be
   opened. The enrichment no longer becomes the project's current step: the project stays at the table the analysis
   ran on, and the enrichment result is kept with it and in the session file (results are unchanged); the differential
   analysis tab keeps its results after an enrichment run. A session file saved by an earlier version after enrichment
   opens at that table with a notice. The Summary's save now writes the integration input even when no session was
   exported since the project was opened, or the last export does not hold the current table (including after a
   Revert to an earlier normalised table, which was refused before), and says how to save a session file; after a
   second enrichment run the integration input is written (before, it was removed). The session file states the
   normalisation method that was run (before, the method selected when exporting; on DIA with limpa, the method of the
   protein normalisation step) and, on DIA with limpa, the RUV mode of the last RUV covariates run. 'Save Workflow
   Arguments', 'Generate Report' and 'Export Session State' refuse, as in the other omics, when the current table is
   not a normalisation result, and the saved parameters name the current normalised table. The enrichment's Run is
   refused when the differential analysis it would use is no longer current. 'Copy to Publication Directory' still
   proceeds after a refused save, as in the other omics. To check an earlier session file: the 'Normalization' line of
   filtered_session_summary.txt was the method selected at export; the normalisation step of analysis_record.json gives
   the method run. Known limit: a session file saved by an earlier version after the enrichment, then 'Run
   Normalization & RUV' again without a Revert, now opens, but its analysis record still lists that earlier
   enrichment as the last step, as if it had been run on the current table (no number changes) (KIT-216).

 * Every omic: when the table changed after the differential analysis (a Reset and a new run, a Revert, the
   correlation filter applied again, or Quality Control reverted) and the analysis was not run again, the Summary's
   'Save Workflow Arguments', 'Generate Report' and 'Copy to Publication Directory' now refuse with a message; a
   refused Save also removes this omic's earlier integration input. 'Generate Report' and 'Copy' also refuse when the
   results folder holds differential analysis files that no analysis of this session made (from an earlier session,
   an opened session file, or a contrast the last analysis did not produce), and name them. The differential-analysis
   tab of lipidomics, metabolomics and transcriptomics now clears its results when the table changes, as proteomics
   already did, and after a session file is loaded and the table then moves, the next analysis runs on the current
   table. Before, the saved parameters, the report and the publication folder could combine one table's parameters
   with another table's differential analysis. 'Generate Report' after
   the analysis was run again since the last 'Copy' now asks for 'Copy' first. A saved analysis record whose
   differential analysis was run on another table than its final one no longer replays. To check an earlier save: in
   analysis_record.json, the differential_abundance entry's source_state should be the last step's state, or, for
   proteomics with enrichment, the last state before enrichment_completed; if it is empty or names another state, run
   the differential analysis again and save again (KIT-212).
 * Every omic: each differential analysis now first removes the files it writes that an earlier analysis left (the
   heatmaps and the combined heatmap PDF in lipidomics and metabolomics; in proteomics the significance-count barplot
   and a comparison's interactive volcano page or its not-available note), so a figure the newest analysis did not
   draw (for example the heatmap of a comparison with nothing significant) is no longer copied or reported as
   current. Heatmaps saved with 'Save Heatmap' are kept; in proteomics those of the comparisons the latest analysis
   ran are copied with the results, whatever settings they were saved under; one of another comparison stops Copy, as
   before. If an earlier file cannot be removed (for example, it is open in another program) or the new files cannot
   be written, the analysis says so, and 'Copy to Publication Directory' and 'Generate Report' refuse until the
   analysis is run again (unless the results folder cannot be written to at all, when nothing is removed). They also
   refuse with a message until 'Save Workflow Arguments' is pressed again when a step or the differential analysis
   was run, reverted or changed after the last save (or MultiScholaR was updated since); this is checked against the
   analysis record that save wrote, so a project whose last save wrote none is not checked. Before, they paired the
   last save's parameters and analysis record with the newer results (KIT-243).
 * Proteomics enrichment: a list of up- or down-regulated proteins that could not be tested (on g:Profiler none of its
   proteins has a gene name; on the Gene Ontology route none has a Gene Ontology annotation that the analysis tests) is
   now shown in the tab, the download and the report as 'Not tested', with the reason, and is recorded in the analysis
   record; a direction in which no protein passed the cutoffs now says 'no list'. Before, both looked like a list in
   which no term was enriched. A list that was tested and in which no tested term holds one of its proteins is shown,
   as before, as tested with no term. On the Gene Ontology route a comparison that has a list but no tested protein
   with an annotation, or no Gene Ontology term of 10 to 500 tested proteins, is now refused with a message, as is a
   run in which the test of a list stops with an error (on both routes); records of such runs made before this change
   no longer replay. On g:Profiler, a list with no significant term cannot be told apart from a list in which the
   service recognised none of the gene names; the report says so (KIT-215).

 * The help for the RUV grouping variable in proteomics advised selecting 'batch' for TMT. That advice was wrong: with
   'batch' the correction is built from the differences between your groups and the differences between batches stay.
   To check an earlier analysis, look for 'RUV grouping variable' in its study_parameters.txt (or the normalisation step
   of its analysis record); if it is not 'group', run the normalisation again with 'group' and, if you know the batches,
   add batch to the model formula. The normalisation tab now warns when the chosen column puts samples of different
   groups together (KIT-174).
 * Proteomics: 'Reset to Pre-Normalization' now returns to the table the normalisation started from. Before, it
   returned to the newest of a fixed list of step names. When the normalisation had started before the Protein
   Replicate Filter, that was, on label-free (MaxQuant, FragPipe, Spectronaut) and TMT data, the design table (so the
   next normalisation ran without the quality-control filters), and on DIA with iq a peptide table (undoing the protein
   roll-up and protein Quality Control; the next normalisation then failed). On DIA with limpa every Reset returned the
   precursor roll-up (undoing Log2 Matrix, Peptide Accession Cleanup, DPC Quantification, Between-Sample Normalisation
   and the Peptide Count Filter). Reset pressed before any normalisation also undid Quality Control steps; it now leaves
   Quality Control as it is. When the starting table can no longer be found, Reset now changes nothing and says so
   (KIT-225).

 * Proteomics and transcriptomics: the published count of significant features, its figure and (proteomics) the report
   sentence 'there were n upregulated and m downregulated proteins' now use the significance threshold set in the DA tab.
   Before, they used q (FDR) < 0.05 whatever threshold was set, while the volcano plots and the report's methods sentence
   used the threshold set, so a report could state one threshold and count at another. The proteomics count table now
   has a `q_threshold` column, as the lipidomics and metabolomics tables do, and the report's count sentence states its
   threshold, '(q-value < t)'. In transcriptomics the published volcano plot, the significance bar chart, the list of
   top genes and the interactive volcano plot used 0.05 in the same way. At the default threshold (0.05) the counts do
   not change. Lipidomics and metabolomics already counted at the threshold set (see the next item for their up and down
   columns). A project opened from an earlier
   version keeps its count table, figures and top-genes list until the differential analysis is run again, and a report
   made from it before then still prints the counts at 0.05; a transcriptomics report rendered then captions the earlier
   top-genes list with the threshold set, although the list was made at 0.05 (KIT-220).
 * Lipidomics and metabolomics: the published table of significant counts (`lipids_num_sig_de_molecules`,
   `metabolites_num_sig_de_molecules`, `.tab` and `.xlsx`, and the lipidomics copy in Publication_tables) showed 0 in its
   `up_regulated` and `down_regulated` columns in every analysis; they now give the numbers of features called up and
   down. Its `significant` column, its bar chart and every other output were right (KIT-220).
 * Proteomics: the interactive volcano plot now colours proteins by the threshold and fold-change cutoff set; before,
   it coloured only proteins with an absolute log2 fold change of at least 1, at every setting (KIT-220).
 * Lipidomics, metabolomics and transcriptomics: the DA tab's summary states the threshold the analysis ran at, which
   its counts use, and says so when the threshold box has been changed since; proteomics says so when the fold-change
   box differs from the cutoff the analysis ran at (KIT-220).
 * Reports: the paragraph on removing unwanted variation (RUV) now states what was run. A manually set RUV is no longer
   described as an automatic optimisation; a skipped RUV is no longer attributed to 'dataset constraints'; when the
   analysis did not record whether RUV was applied, or which design column it used, the report says so; a design
   column other than the experimental groups is described as it was used. A project keeps the copy of the report
   template made at its first report; projects that generated a report before this version keep the earlier text
   unless that copy (`scripts/<omic>/<template>.rmd`) is removed (KIT-227).
 * Reports (lipidomics, metabolomics): the report now reads the study-parameters file the application writes. Since
   March 2026 the application wrote this file in a form these two reports did not read, so a report generated in the
   application showed 'Error running Main function: …' in place of its Sample Details and no Methods, Results,
   Comments or differential-abundance text. The Methods now print again, with the number of assays, the log
   transformation, the between-sample normalisation and, for each assay, the number of unwanted components removed and
   of control features, as the study-parameters file records them. Some of the text these two reports now print again
   is not computed from the data, or can be false for the analysis that was run (for example, internal-standard
   normalisation is reported as applied when no internal standard matched); that text is corrected in this release
   (KIT-236). A report generated after a save that failed (the short
   study-parameters file the application writes on an error) still shows 'Error running Main function: …'; that file
   records no assays. A project keeps the copy of the report template made at its first report; projects that
   generated a lipidomics or metabolomics report before this version keep the earlier template unless that copy
   (`scripts/<omic>/<omic>_report.rmd`) is removed (KIT-235).
 * `daAnalysisWrapperFunction()`, an older scripted proteomics function not used by the application, no longer stops
   with 'is.data.frame(df) is not TRUE' after its differential-abundance step. It passed its per-comparison result
   tables one list level too deep to the step that builds its summary tables, so it stopped on every input and returned
   nothing. It now returns its tables, plots and counts when the comparisons table has a `full_format` column, as the
   application writes it, or its first column holds `name=expression` strings. The numbers in its tables are those of
   its differential-abundance step, unchanged. It still stops when the comparisons table gives only bare expressions,
   when a group name begins with a digit, and, by our reading (not run), for data quantified with limpa. Its
   gene-labelled volcano plots are not produced, and its first count table counts at q < 0.05 whatever threshold is
   set. It stops with a clear message when `contrasts_tbl` is not a data frame, and reads the comparisons as text,
   so a comparisons column stored as a factor no longer puts one comparison's statistics under another comparison's
   name (KIT-218). Before this fix every call with such a column stopped with an error first, so the mix-up was never
   delivered to a user.
 * Proteomics, scripted differential abundance: `differentialAbundanceAnalysis()` given several comparisons in one call
   fitted all of them but built its significance table, wide and long tables, count tables and volcano and p-value
   plots from the first comparison only, without a message; `protein_deAnalysisWrapperFunction()` (and
   `deAnalysisWrapperFunction()`) given a plain data frame of several comparisons analysed only the first. Both now
   return every comparison asked for; each comparison's values are the same as a call with that comparison alone (bit
   for bit in a model without covariates; to floating-point rounding when the model has covariates). No reported
   value was wrong for comparisons given as text; comparisons were missing. The application asks for one comparison
   per call and is unchanged. `outputDaResultsAllContrasts()` still expects one comparison per list element.
   `differentialAbundanceAnalysis()` now also accepts a tibble (it stopped with an error before). With several
   comparisons the long table's per-sample columns are numbered rather than named by sample. Both functions now stop
   with a clear message when `contrasts_tbl` is not a data frame (before: an error, 'incorrect number of dimensions', for
   a vector or a list; a one-column character matrix was read, by every row in `differentialAbundanceAnalysis()` and by
   its first value in `protein_deAnalysisWrapperFunction()`), and read
   the comparisons as text: with a comparisons column stored as a factor whose levels were not in row order,
   `differentialAbundanceAnalysis()` labelled one comparison's results with another's name (KIT-221).
 * Proteomics: the enrichment tab's 'Download All Results' now writes its archive itself. Before, it needed a separate
   `zip` program, which the installed Windows application does not have (and which some Linux computers lack), so on
   those computers the download produced no archive. This change does not alter the files in the archive (KIT-241).

 * study_parameters.txt: in the analysis-record section, a parameter that names an earlier result of the same analysis
   (the correlation filter's sample pairs; the transcriptomics logCPM and RUV choice; the proteomics enrichment's input
   tables) now says which earlier result it is (for the correlation pairs and the transcriptomics inputs, the step
   number that produced it; for the enrichment, each contrast's differential abundance results). Before, it showed an
   identifier of the session's internal store, which differs between sessions and projects, so two runs of the same
   analysis gave different files and the value looked like a checksum when it was not. The identifier is still in
   analysis_record.json. No result changes. Limit: analysis_record.json still names each result by its identifier in the
   project's internal store, and its identity_sha256 values are computed over those identifiers, so two projects that
   run the same analysis write different records; a record replays inside a copy of the project that made it. The
   integration's study parameters likewise print a 'Checksum of the model's identity' that is specific to the project
   (KIT-213).

 * Proteomics: 'Export Filtered Data Session', and the session archive that 'Save Workflow Arguments' refreshes in the
   Summary tab, now refuse with a message when the current table is not the normalisation tab's last result, for
   example after a quality-control step was reverted or applied again following normalisation. Before, the session
   file named that table as current while carrying the earlier normalisation's results. 'Export S4 compatibility RDS',
   which runs only in a guarded diagnostic session, refuses in the same case. The session export now takes its results
   file and its statement of whether RUV was applied from the normalisation that was run, not from the current RUV
   setting; a missing file is reported plainly and no longer blocks the next steps until the application is restarted.
   A Summary save refused because the current table is not the normalisation tab's last result also removes the
   proteomics input that the Integration tab reads from an earlier save, as in the other omics. Exports made at the
   end of the normalisation tab, and projects reopened from them, are unchanged, except that the session file now
   states the RUV mode of the run: on DIA with limpa the RUV covariates step's mode, and 'none' where the chosen rule
   applied no RUV, rather than the RUV setting shown. In a session file exported before this version, the 'RUV Mode'
   line of filtered_session_summary.txt is the setting shown at export. The RUV the run applied is in the project's
   analysis_record.json (the normalisation step's ruv_applied) and in the normalisation tab's RUV summary. No result,
   report or Methods text used that line (KIT-206).

 * Lipidomics and metabolomics: the differential analysis no longer stops with 'prior.weights contain NA values' (or
   'covariate contains NA or infinite values') when an assay holds a feature with no value in any sample. Examples are a
   feature below the detection limit everywhere, which the intensity filter keeps, or a feature measured only in samples
   the correlation filter removed. Such a feature is not tested: it appears in each comparison's table without a fold
   change or p-value and is counted in the summary's 'Not tested' line, and it no longer affects any other feature's
   result. Before, the assay's analysis failed, and the whole analysis stopped when every assay failed. A saved analysis
   that failed this way now completes when it is replayed. With the default settings every result produced before is
   unchanged, except in an assay of only one or two features, one of them without values, where the B statistic changes;
   an assay that failed this way while the other assays completed now has results too, also when the saved analysis is
   replayed. The older S4 method `differentialAbundanceAnalysis()` on lipidomics and metabolomics objects runs the proteomics test and is repaired with it (see the proteomics entry below, KIT-200). With the trend option off (available only when calling the functions directly), on data that contain such
   features the result tables change: those features move to the end of each table without an average intensity. With
   the robust option also on, the other features' results change, to those of the same data without them. With RUV
   factors in the model these features were already left out of the tables and listed separately; that is unchanged. An
   assay in which no feature has any value is now refused with 'no feature has a value in any sample, so nothing can be
   tested'. `runLipidsDA()` and `runMetabolitesDA()` return `features_without_values` (per assay, the ids) when there
   are such features (KIT-196).
 * Proteomics: the differential analysis no longer stops with 'prior.weights contain NA values' (or 'covariate contains NA
   or infinite values') when a protein has no value in any of the analysed samples, for example a protein measured only
   in samples the correlation filter removed. As for lipidomics and metabolomics, such a protein is not tested: it
   appears in each comparison's table without a fold change or p-value and does not change any other protein's
   differential-abundance result. Like every row without a p-value, it is left out of that comparison's enrichment
   background (KIT-205). This applies to every
   proteomics analysis route except DIA with limpa, which was not affected, and to the older
   `differentialAbundanceAnalysis()` on lipidomics and metabolomics objects. Results of analyses that completed before
   with the default settings are unchanged, except for data of only one or two proteins, one of them without values,
   where the B statistic changes. When the trend option is off (possible only in scripted calls) on data that contain
   such proteins, their rows move to the end of each table without an average intensity and are no longer in `fit.eb`; with the robust option also on and unequal residual degrees of freedom, the other proteins' results can change slightly, to those of the same data without them. Data in which no protein has any value is
   refused with 'no feature has a value in any sample, so nothing can be tested'. `runTestsContrasts()` returns
   `features_without_values` (the ids) when there are such proteins (KIT-200).
 * Proteomics: proteins that could not be tested in a comparison (no value in a compared group, or none in the
   analysed samples) are now counted as 'Not tested'. The differential-abundance summary always shows the line
   'Not tested (no value in a compared group): n' (0 when every protein was tested); before, such proteins were
   counted only in its total. In the application and the `differentialAbundanceAnalysis()` method, the table of
   significant counts (`*_num_sig_da_molecules.tab` and `.xlsx`) lists them as 'Not tested' instead of 'Not
   significant' when there are any, and the bar chart of every status that `outputDaAnalysisResults()` writes shows
   them as their own bar. This change alters no other result. Analyses saved by an earlier version keep their table of
   significant counts until the analysis is run again (KIT-204).
 * Lipidomics and metabolomics: after Quality Control was reverted past the normalisation, or after 'Reset to
   Pre-Normalization', 'Apply Correlation Filter', 'Skip Filtering & Proceed to DE', 'Export Normalized Data' and the
   differential analysis could run on data that had not been normalised (no internal-standard step, no log2, no
   normalisation), and reported the analysis complete. They now stop with a message asking to run the normalisation
   again. Lipidomics, metabolomics and transcriptomics: pressing 'Run Normalization Pipeline' a second time without
   Reset normalised the already normalised table (log2 applied twice), and in transcriptomics a second run with fewer
   factors stopped with an error and kept the first run's factors (seen with 2 then 1), and the expression filter
   applied after normalisation kept factors estimated on the unfiltered genes; it now runs again from the table the
   first run started from, and it is refused on a table loaded from a session file and while a step is still running.
   Quality-control steps can no longer be applied to a normalised table; the message names the step to Revert to. A
   table that carries the name of a normalisation step is treated as normalised even when it was made by a script, or
   loaded from a session file, rather than by the tab: quality control and the normalisation refuse it, and the message
   asks to Revert to the last quality-control step (or, when none is left, to import the data again). Scripts that call
   the package's step functions directly are not guarded (in proteomics the exported quality-control step functions
   refuse a normalised table, the internal computations do not); a script decides which table it passes. The
   differential analysis no longer runs on a session file named after a design, quality-control, reset,
   internal-standard or log2 state (such a file was exported after Quality Control was reverted past the normalisation).
   Results change only for sessions that took these routes; analysis records are not changed, and replaying one repeats
   the steps it recorded. To check an earlier lipidomics or metabolomics result, open its analysis record
   (analysis_record.xlsx, exported with the results). In the sheet 'analyses', the column source_state names the table
   the differential analysis tested. If that name ends in _intensity_filtered, _duplicates_resolved, _qc_complete,
   _reset, _itsd_norm or _log2, the analysis tested values that were not normalised, or not fully. If it ends in
   _correlation_filtered or _norm_complete, look at the sheet 'steps': unless a log2 step (state ending _log2) and a
   normalisation step (state ending _normalized) stand between the quality-control steps and that state, the analysis
   tested values that were not normalised. If the sheet 'steps' starts from a session file loaded with 'Load Filtered
   Session' (one step, operation 'legacy'), the record cannot show how that file was made: this version refuses files
   named after a design, quality-control, reset, internal-standard or log2 state, and a file named after the correlation
   step is affected only if Quality Control was reverted before it was exported. A second normalisation run without
   Reset, and quality control applied after normalisation, do not show in the sheet 'steps'. They show in
   analysis_record.json: the first internal-standard or log2 step's input (input_entity_ids), or a quality-control
   step's input, is the result (result_entity_id) of a normalisation, RUV or correlation step. The data were then
   normalised twice, or filtered after normalisation. Run such analyses again with this version (KIT-194).

 * Lipidomics, metabolomics and transcriptomics: the Summary tab's 'Save Workflow Arguments', 'Generate Report' and
   'Export Session State' now refuse with a message when the current table is not the result of the last
   normalisation, for example after Quality Control was reverted or the normalisation was reset after it ran. Before,
   the saved final object (<omic>_<label>_final_s4.RDS), the study parameters and the analysis record could describe
   the quality-control table (not normalised), an empty object, or an earlier normalisation, while the differential
   analysis shown came from the normalised data. A refused save writes nothing and removes the omic's integration
   input folder (integration/<omic>/), as a save without a final table already did, so the Integration tab does not
   read an earlier input after a refused save. This includes an input saved earlier in the same session: after a
   Revert and a refused save, run the normalisation again and save before integrating. 'Generate Report' and 'Export
   Session State' refuse without removing anything. After a Reset, press Revert once in a Quality Control sub-tab (or
   run the normalisation again) before saving; after one Revert to the RUV-corrected table that table is saved; a save
   right after a run, before the correlation step, is allowed; the Summary does not check that the differential
   analysis shown was run on the table it saves. Transcriptomics no longer writes an earlier normalisation's RUVIII
   matrix as the integration file: after a second normalisation without a new RUVIII export the save says so. In every
   omic, proteomics included, a save whose integration input is refused for another reason now names the reason. Saves
   at the end of the normalisation, after its correlation step or Skip, and after the differential analysis are
   unchanged. To check an earlier save: open analysis_record.json in the folder of study_parameters.txt (the same save
   wrote both). If the last step it lists is not a normalisation result (a state ending in _normalized,
   _ruv_corrected, _correlation_filtered or _norm_complete, or loaded_for_de; for transcriptomics trx_ruvs), for
   example a quality-control, Reset, internal-standard or log2 state, that save's final object, study parameters and
   (transcriptomics) integration file do not describe the normalised analysis: save again with this version. A
   transcriptomics save that showed 'Study parameters saved with warnings' after a second normalisation may have
   written the earlier RUVIII export as transcriptomics_normalized_data.tsv: run the RUVIII export and save again
   (KIT-207).

 * Summary, every omic: a Save that does not write a new integration input (refused for any reason, failed, interrupted,
   or transcriptomics without its RUVIII export) now removes the omic's earlier input (integration/<omic>/) and the file
   saved beside it (<omic>_<label>_final_s4.RDS; transcriptomics_normalized_data.tsv) and says so, so the integration
   cannot import an input the last Save did not write. Every Save removes the omic's earlier file of that kind at its
   start, so a Save under a new experiment label also removes the earlier label's file. Before, only a Save refused for
   its table, or one with no final table, removed it. An input written by a successful Save stays until the next Save:
   changes made after it, in the same or a later session, reach the integration only when the Summary is saved again;
   the 'Saved' column of the integration's input list shows when each input was written. A failed publish of a new
   input no longer says that a previous input is kept when there was none. A Save pressed again while a background
   step is finishing a failed publication removes the input too and says so: finishing that publication does not write
   it again, so save once more before integrating (KIT-228).

 * Transcriptomics: the differential analysis now runs after a normalisation without removal of unwanted variation (the
   RUV option 'No removal of unwanted variation', or an RUV design whose rule finds no unwanted factor, k = 0). The
   model is then ~ 0 + group, tested with the edgeR quasi-likelihood F-test. Before, the Differential Analysis tab
   refused these runs with 'Run the normalisation first', although the normalisation had run. Runs that applied RUV are
   unchanged. Both cases are offered only when the RUV design panel is switched on. For every user, the message shown
   when the Differential Analysis tab is pressed before the normalisation now reads 'Run the normalisation first: the
   differential analysis runs on the normalised data.', and the tab's model help says that the RUV factors enter the
   model only when the normalisation added them. The report then states that no correction for unwanted variation was
   applied.

 * Transcriptomics: on runs of the RUV design panel (the option 'No removal of unwanted variation', an RUV design whose
   rule finds no unwanted factor, or any RUV design that adds factors), the Differential Analysis tab no longer reports
   'Could not save results to disk: non-numeric argument to mathematical function' after writing the result tables and
   figures. The RUV grid summary (`ruv_optimization_summary.txt`) is written only for runs that used the RUV grid
   search; the other runs have no grid to summarise, and their RUV choices are in the analysis record and the report.
   Files written by an earlier run of the same project that used the RUV grid search (this summary, the
   canonical-correlation panels and the grid workbook) are not removed, and describe that earlier run. Runs that used
   the RUV grid are unchanged. The RUV design panel is off by default.
 * Proteomics normalisation run again after changes in Quality Control now uses the current quality-control result.
   Before, once normalisation had run, every later run reused the protein table the first run had read until Reset was
   pressed, and in some cases even the first run used a table from before the latest quality-control changes, so
   filters changed or completed afterwards were silently ignored (DIA, label-free and TMT; DIA with limpa was not
   affected). Results of such a run change: normalisation, RUV, the correlation filter and the differential analysis are
   now computed from the filtered table the Quality Control tab shows, the pre-normalisation figures and the
   pre-normalisation column of the composite QC figure are redrawn from that same table, and a notice says that the
   table differs from the previous run's. A run with no quality-control change in between gives the same results as
   before. The protein quality-control steps can no longer be applied to a normalised table; press Revert in the Quality
   Control tab to change quality control after normalisation. If a project saved earlier already holds quality-control
   steps applied to a normalised table, normalisation now stops with a message naming the step to go back to, instead
   of normalising an earlier table or normalising the data twice. "Apply Correlation Filter" and "Skip Filtering &
   Proceed to DE" now stop with a message when quality control has changed since normalisation, instead of filtering
   the earlier normalisation's result. Saved projects and analysis records are not changed; in a project saved before this release in which
   normalisation was run again after a quality-control step was reverted or applied again, that run used the earlier
   table, and its analysis record names the quality-control result as the step's input; to recompute such a project,
   press Revert in the Quality Control tab back to the step you changed, apply the steps again and press "Run
   Normalization & RUV"; replaying a record repeats the steps it recorded (KIT-182).

 * Proteomics: when protein annotation from UniProt is empty or incomplete the app now says why, keeps the notice
   until it is closed, writes the fact into the analysis record, and no longer keeps an empty or incomplete answer
   for the next attempt. An incomplete annotation stays marked as incomplete when the project is saved and reopened.
   Projects whose annotation was empty under an earlier version: save the design again. Enrichment now refuses to run
   when the project has no protein annotation (previously: the UniProt GO route stopped with a 'column not found'
   error, and the g:Profiler route was sent no protein, since data imported in the app carry no gene names of their
   own). An earlier analysis record whose enrichment ran without any protein annotation is no longer replayed: the
   replay is refused, because that run had nothing to test. Each request to UniProt is now tried up to three times,
   and asks for each protein by its accession only (`accession:` terms; an isoform is asked for by its canonical
   accession, as the design step already did), so an answer holds exactly the requested entries; a protein UniProt
   has merged into another entry (a secondary accession) still gets no annotation. DA tables written before the
   annotation was retrieved keep their blank gene names until the DA is run again. (KIT-175)
 * Proteomics: when the protein table built in a script already carries gene names and the protein annotation is
   also present, the differential analysis tables lost every gene name (the two name columns collided); they now take
   the annotation's name and fall back to the table's own. In such tables a column that both carry is now named
   `<name>.input` (the table's) and `<name>` (the annotation's), where it was `<name>.x` and `<name>.y`. On the
   g:Profiler enrichment route, a run in which a comparison has proteins in its up or down list but none of its
   proteins has a gene name is now refused with a message instead of being saved as a run with no terms. A direction
   (up or down) whose proteins all lack gene names is no longer sent empty: it is reported as not tested, by a warning
   when the run finishes and in the analysis record (`enrichment_lists_not_tested`); the enrichment tab, the download
   and the report show such a list as 'Not tested' (KIT-215). The analysis record also states,
   for each comparison, how many of its proteins have no gene name and were therefore left out of the lists and the
   background (`enrichment_unnamed_proteins`). An analysis record of a run that is now refused, made before this
   change, no longer replays; it is refused with the same message. The first change does not affect data imported in
   the application, whose names come from the annotation; the others change only g:Profiler runs in which some
   protein has no gene name (KIT-208).
 * Proteomics enrichment, g:Profiler: the results table, its downloads and the tab's 'Download results' archive no
   longer show g:Profiler's adjusted p-value under the names pvalue and qvalue; p.adjust holds it, a new column
   p_adjust_method names the correction as g:Profiler reports it (for example g_SCS; 'not recorded' when the answer
   does not say), and Count is the number of the list's genes in the term (it showed the term's size). The published
   per-comparison enrichment tables and the enrichment workbook also carry p_adjust_method. The g:Profiler figure's
   axis and hover text, in the application, the published figures and the report, now say 'adjusted p-value' (the
   points do not move), and the archive's summary says 'Adjusted p-value cutoff'. No term, flag or order changes.
   Projects saved before this change show the corrected table when opened; files written or downloaded before it
   (the published tables, figures and report included) keep the old labels until the enrichment is run again.
   Present since the legacy pipeline (KIT-226).

### Scientific changes

 * Proteomics (DIA, label-free, TMT, and DIA with limpa) and transcriptomics: the normalisation tab now opens
   with the recommended way of handling unwanted variation. For DIA, label-free and TMT, the estimated factors are now
   included in the differential test instead of being subtracted from the values first. For DIA with limpa and for
   transcriptomics the factors were already in the test; they are now estimated from all proteins or genes within the
   groups, with their number estimated, instead of from the controls and number the earlier search chose. The
   corrected values are still calculated for the plots, the exported tables and the multi-omics integration. The earlier approach remains available under
   'Approach of earlier versions', with the measured false discovery rates beside it. Estimating the number of
   factors needs the R package sva (included in the installers). Saved analyses replay as they were made; scripts
   that name no approach still run the earlier one, and scripts that name an approach now get it (proteomics and
   transcriptomics). Lipidomics and metabolomics are unchanged (KIT-304, VAL-491, VAL-495). Simulated data only.

 * Lipidomics and metabolomics: the normalisation tab now opens with RUV switched off ("Skip RUV"), so a run started
   without touching the RUV control no longer applies RUV-III. Automatic and Manual are still available from the same
   control. Replaying a saved analysis record that used Automatic reproduces it with Automatic; a new run starts from
   the tab's choices. This is the starting choice for the first alpha while the final default is decided; proteomics,
   DIA and transcriptomics are unchanged (KIT-294).

 * Proteomics (DIA, label-free, TMT): the protein missing-value filter no longer counts a value at or below the
   intensity threshold (the 1st percentile of all values, by default) as missing; before, it did while the
   differential analysis used the value. A value counts as missing only when it is absent. The clean-up after RUV and
   the strict mode now also count missing values only; neither was measured. Proteins kept with such a value in one of
   the two groups compared are marked in the results table (column low_intensity_value): in simulated data, unchanged
   proteins holding one reached p < 0.05 1.9 times as often as other kept proteins (1.83 to 1.96; 1.5 to 3.3 across
   the simulated settings, about 3 where a quarter of the values are missing; measured at the 1st percentile only).
   The percentile now only sets which values are marked. On the DIA route the peptide intensity filter runs first,
   defaults to 2 groups and counts values below its own threshold as missing, so at the defaults this protein-level
   change removes almost no additional protein; the flag still marks proteins that hold a low value. A session saved
   before this version has no marks until the filter is applied again, and each step of a saved record keeps its own
   rule. Records made before replay with the earlier rule; a step made now lists `threshold_values_in_filter =
   present`. A report made without a saved analysis record says that the rule is not recorded. If you hold a label-free or TMT session whose design was saved before 2026-11-24 with a development build, save the design again before continuing, because such a design can hold a zero for an intensity that was not measured, and the filter now counts a zero as a measured value. (KIT-280, VAL-354,
   VAL-365, VAL-408)

 * Lipidomics and metabolomics, RUV-III (Automatic and Manual, the default design): the negative-control features are
   now chosen from a one-way analysis of variance on the RUV grouping column, and the automatic number of factors
   removed is capped by the number of samples. Before this version the grouping column was removed before that analysis,
   so no feature was tested and the controls were simply the first rows of each table, in the order the table held them,
   and the automatic search had no upper limit on the number of factors it removed (up to 10 with 2 groups of 6 samples,
   the number of samples minus the number of groups). Proteomics was not affected.

   The controls are now the features with a Benjamini-Hochberg q-value above 0.05 that were measured in at least two
   groups, taken from the highest p-value down; features with equal p-values are taken in the order of their names, so
   the table's row order no longer decides. A feature measured in only one group is never a control.

   The automatic search is unchanged, but the number of factors it finds is now capped as in proteomics: at most 2 with
   fewer than 15 samples, 3 below 40, 4 below 80, 5 above. When the cap reduces it, the step says so, naming the assay,
   the number found and the number removed. In Manual mode the number you choose is kept, with a warning when it is
   above the cap. The record keeps the number found, the cap and the number removed, and whether each assay was
   corrected. Because the controls are now the features that differ least between the groups, the automatic search can
   find, at every percentage it tries, fewer controls measured in every sample than the number of factors it found; an
   assay can then end with no usable percentage where the earlier row-order controls had one (in a simulated set of 24
   samples with 5 % of values missing at random, one of two assays). Such an assay is left out of the RUV-corrected data
   and recorded as 'dropped'; how often this happens is being measured before release.

   Evidence (simulated lipidomics data, KIT-172's generator, 2 groups of 6 samples, one unwanted factor, without
   internal-standard normalisation: it was requested but did not act on the simulated standards; capped at 2 factors;
   metabolomics gave identical results on the 100 data sets checked): the new rule was no worse than the earlier repair
   with the same cap in all eight scenarios tested, by pre-declared margins (0.10 on the share of data sets with any
   false call, 0.05 on the false discovery proportion; intersection-union test at 5 %), for lipidomics and metabolomics
   alike. Without the cap the new rule chose 5 to 6 factors on average and made many false calls (in data sets without
   real differences, 32 to 34 of 50 had at least one); with the cap the false discovery proportion was 0.03 to 0.04
   where the unwanted factor was not tied to the groups. When the unwanted variation happened to line up with the
   groups, both rules that compare groups to choose controls still made a false call in about one null data set in five
   (against about one in twelve for controls chosen blind to the groups). The evidence was produced with the correction
   as it was before this version's level-keeping change (each feature shifted by a constant). The search's number of
   factors, its percentage and its controls do not use the correction, so they are as measured; the false-call figures
   do depend on it, because the differential analysis moderates each feature's variance by its mean abundance; that
   change, measured separately, moved the average false discovery proportion and power by at most 0.0007. Caps of 3 to 5
   at larger sample sizes are not yet measured. Below 12 samples the cap of 2 is a larger share of what the test has
   left: with 2 groups of 3 samples, removing 2 factors leaves 2 of the 4 degrees of freedom the test counts, and with 2
   groups of 2 it leaves none; this was not measured either (the limit is stated and the cap's rule kept, VAL-289).

   Runs whose design names a group with 'pool' now leave those samples out of the control analysis, as proteomics does.
   A grouping column missing from the design is now refused with a message instead of the assay being skipped silently;
   scripts that call `getNegCtrlProtAnovaHelper()`, or the peptide percentage search, with a design lacking the grouping
   column now get an error instead of row-order controls. Analysis records made before this version replay with the
   controls and the number of factors they used.

   The simulation figures shown for this design in the RUV design panel (for example 47.0% false discoveries in the
   reference scenario) were measured with the earlier selection on tables whose rows were in random order; the panel now
   says so.

 * Lipidomics and metabolomics RUV-III correction (Automatic and Manual, the default): each feature now keeps its mean
   abundance after the correction, as in proteomics. Before, every feature's corrected values were shifted by a
   constant that depended on the control features' levels and on the unit the intensities were expressed in. Fold
   changes are unchanged where the sample-correlation filter keeps the same samples. The moderated p- and q-values of
   the differential analysis can change, because limma's variance trend is fitted against each feature's mean
   abundance, and the sample-correlation filter can keep different samples. The abundances in the exported and
   displayed tables, the sample-correlation plot, the session file and the RUV-corrected matrices offered to the
   integration change; PCA, RLE and the PC boxplots do not. Analyses recorded before this change replay as they were
   made. Transcriptomics: the RUVIII export file and the RUV-corrected integration input keep each gene's logCPM
   level; the differential analysis is not affected (KIT-224).
 * Lipidomics, metabolomics and proteomics: the TREAT test now uses the same variance moderation as the main test (an
   intensity trend and robust estimation, as the analysis record and report always stated). Before, it used one prior
   variance for all features without the robust step, so the stated settings had no effect on TREAT results. This
   applies to lipidomics and metabolomics when a log fold-change threshold above 0 is set, and to every proteomics
   analysis of DIA without limpa, label-free and TMT data with the Skip or legacy RUV options (TREAT runs there at
   the default threshold of 0). Results of those analyses change. In simulations with known truth (18 settings for
   proteomics and 18 for lipidomics and metabolomics, which received the same simulated data and, running the same
   code, gave identical results: variance with and without an abundance trend and hypervariable features, with and
   without 20 % missing values that depend on abundance, 2 to 4 groups of 3 to 6 samples, no RUV), the changed test
   was no worse on every one of 982 pre-declared checks. Where variance depends on abundance, the earlier test made
   too many false calls among low-abundance features and too few among high-abundance ones. In proteomics, among
   unchanged features of the lowest-abundance third, the share with p below 0.05 fell from up to 9.6 % to at most 5.8
   %; in the highest third it rose from as low as 3.0 % to about 5 %. In lipidomics and metabolomics, among features
   whose true change equals the threshold, the shares moved from up to 8.1 % to at most 5.2 %, and from as low as 3.4
   % to about 5 %. Without missing values the changed test gave 4.7 % to 5.2 % in every abundance third. With missing
   values that depend on abundance, proteomics at the default threshold still made slightly more false calls than the
   5 % target (up to 5.8 % in the lowest third, false discovery proportion up to 5.7 %, against up to 9.6 % and 6.7 %
   before). Where variance does not depend on abundance, it made slightly more false calls than the earlier test
   (false discovery proportion up to 0.7 percentage points higher). Overall the false discovery proportion changed by
   -1.3 to +0.7 percentage points and power by -1.3 to +3.0. A new analysis with these options no longer reproduces
   an earlier version's statistics; saved analyses replay as they were made, and in scripts the earlier statistics
   are obtained with the trend and robust options off. Reports re-rendered from an analysis saved before this change
   still describe its TREAT step as trended and robust; that step used one prior variance. The RUV panel's "Approach
   of earlier versions" row for classic proteomics is restated from the measurement of this test: worst cell 0.389
   (was 0.385), 10.1 % false discoveries in the reference scenario (was 9.8 %). (KIT-201; methods ledger VAL-127,
   VAL-131)

 * Lipidomics and metabolomics: the intensity filter now counts missing values per group. A feature is kept only if
   it has a value in at least 2 samples of at least 1 group (all samples, if the group is smaller), and then, as
   before, if it is below the intensity threshold in fewer than the chosen proportion of samples. Both numbers are
   settings in the tab and are written to the study parameters; groups named like "pool" are not counted, and a design
   without a group column, or whose groups are all named like "pool", is refused. A zero read as missing at import is not a value. Before, a missing value was not
   counted at all: a feature with no value in any sample was always kept, and the filter kept more features the more
   values were missing. Requiring 2 groups instead of 1 removes features measured in only one group, including strong
   decreases to below detection. Complete tables give the same results as before. Analyses saved before this change
   replay as they were made, and show "not applicable: earlier rule" for the two settings. Scripts that call the
   S4 methods get the new rule; the exported helpers called without groups remove only features with no value, with a
   warning. Known limit until a follow-up change: a new proteomics project's study parameters also list these two
   metabolomics settings (proteomics projects copy every omic's default settings, and already list two older
   metabolomics ones); no proteomics result changes. (KIT-217, VAL-173, VAL-279)

 * Lipidomics and metabolomics normalisation (KIT-242, first part): a normalisation that cannot be
   carried out for an assay is no longer reported as done. When a sample has no value in an assay, that assay is
   normalised between samples on its other samples and the sample is left empty in that assay only, with a notice
   naming both; a sample with no value in any assay is removed from the design, with a notice. When internal-standard
   normalisation is selected and no internal standard is found in an assay, that assay is not normalised to internal
   standards (it is still normalised between samples); the normalisation tab shows the number of standards used per
   assay, and the analysis record and the session summary say, per assay, whether it was applied. A sample without
   internal-standard signal in an assay is set missing in that assay only, and the assay is normalised without it. An
   error in the normalisation method (for example quantile normalisation of a sample with fewer than two values) or an
   invalid assay now stops the step with a message naming the assay. Before, the assay was left unnormalised with a
   warning the application did not show, the tab said 'complete', the record said the step had been applied, and the
   differential analysis was run on those values. The analysis record now states, for each comparison and assay,
   whether q-values or Benjamini-Hochberg adjusted p-values were used, as it already did for proteomics. In
   proteomics, a sample with no value is removed from the protein table and the design before between-sample
   normalisation; before, Scale normalisation then made every value missing, which made a later step stop with an
   unrelated message. On the proteomics routes whose normalisation step also applies RUV
   (DIA without limpa, label-free and TMT), the removed sample is named in a warning on the tab and recorded in the
   analysis record, as on the DIA-with-limpa route.
   Analyses recorded before this change replay as they were made.

 * Lipidomics and metabolomics RUV-III (KIT-242, second part): no assay is dropped any more. A sample or
   a feature with no value in an assay is left out of that assay's control search and correction and stays empty
   there, with a notice naming the samples; the number of samples behind the limit on k counts only the samples with
   values. A feature that the control list does not name is no longer a reason to skip the assay: it is simply not a
   control. When an assay has too few control features observed in every sample, or when the automatic search finds
   no number of unwanted factors supported by the data, that assay keeps its values without RUV, and the tab, the
   analysis record and the RUV summary say so per assay. An error in the search or the correction, or an invalid k,
   now stops the step with a message naming the assay. Before, such an assay was removed from the data (or, when every
   assay failed, the data were returned uncorrected) while the record said RUV had been applied. With RUV factors in
   the model, a sample with no value in an assay is left out of that assay's factors and its differential analysis.
   Analyses recorded before this change replay as they were made. When a group is left with fewer than two samples
   holding values in an assay (for example one sample with no value in a group of two), control features cannot be
   chosen there: that assay keeps its values without RUV, the tab and the record name the groups, and the other assays
   are corrected, in Automatic and Manual mode alike; before, the RUV step stopped (Automatic mode) or the assay was
   left out while the record said RUV had been applied (Manual mode).

 * Lipidomics and metabolomics: the internal-standard pattern proposed at import for every metabolomics file and every
   lipidomics file except LipidSearch (the MS-DIAL pattern, which was proposed whatever the file's format) no longer
   contains `w/o MS2:`, `IS-` now matches only at the start of a name, and a deuterium label in parentheses such as
   '(d7)' is now recognised: the pattern is now `^IS_|_d[0-9]+$|ISTD|^IS-|\(d[0-9]+\)`. MS-DIAL 4 and MS-DIAL 5.0 to
   5.1 mark with 'w/o MS2:' a feature they annotated from the MS1 spectrum without an accepted MS/MS match; these are
   ordinary features, not internal standards. (Later MS-DIAL versions write 'no MS2:' or 'low score:', which the
   pattern never matched.) Before, with 'Apply ITSD normalization' ticked (the default) and no internal standard
   selected in the ITSD Selection tab, every such feature, and every name containing 'IS-' in capitals, was used as an
   internal standard to compute each sample's normalisation factor and was then removed from the data, the
   differential analysis and the reports; the study-parameters file and the report listed them as the standards used.
   With the default between-sample normalisation (cyclic loess) and no missing values that factor was undone by the
   next step, so the lasting effect was the removal; with 'None' or 'Scale' the factor also shifted the fold changes.
   With ITSD unticked they were still left out of the integration model. A new import of the same file now gives
   results different from 0.9.0: these features are kept and tested, and where no labelled standard remains in an
   assay, no internal-standard normalisation is applied to it. The normalisation tab now names, per assay, the rows it
   used as internal standards (annotation and identifier) in its log and a notification, and the analysis record lists
   them; the import's pattern box says where the pattern is matched, that the match is case-sensitive and that matched
   rows are removed; the integration's Sample Matching tab and its record name the rows marked as internal standards in
   each data set. Projects imported before this change keep the pattern they were imported with and replay as they
   were made; where that pattern matched such features, the report, the analysis record and the integration tab say so
   in one sentence. Re-import the files to use the new pattern (KIT-260).

 * Lipidomics and metabolomics: the intensity filter now counts only the samples of the design. Before, it took every
   numeric column of the table as a sample, both when it set the intensity threshold at the chosen percentile and when
   it counted in how many samples a feature was below it. An MS-DIAL table imported with its default identifier column
   ('Peak ID' or 'Alignment ID', whichever the export has), whose identifiers are whole numbers, had that column counted
   as a sample, so the threshold could be set by identifier numbers and whether a feature was removed could depend on
   its row number. For example, on an MS-DIAL metabolite table of 8 features and 4 samples at the 10th percentile and
   0.5, the threshold was 4.9 instead of 16,410 and no feature was removed instead of 2. A custom-format table with a
   numeric identifier or annotation column was affected in the same way, and so were designs imported from a folder
   whose tables hold MS-DIAL's numeric columns (retention time, m/z, scores). Tables with no such column (for example
   LipidSearch imports, and custom imports whose
   identifier and annotation columns are text) give the same results as before. Analyses saved before this change
   replay as they were made. A design sample that is missing from a table or is not numeric is now refused with a
   message. The helpers `lipidIntensityFilteringHelper()` and `metaboliteIntensityFilteringHelper()` take a new optional
   argument `sample_columns`; without it they count every numeric column except the identifier column and warn which
   columns they counted. (KIT-202, VAL-118)

 * Lipidomics and metabolomics: duplicate resolution now chooses, for an identifier listed more than once, the row with
   the highest average over the design's samples. Before, it averaged every numeric column of the table. So a numeric
   identifier or annotation column (for example a retention time or m/z chosen as annotation, or the numeric columns of
   a design imported from a folder) entered the average and could decide which row was kept. Where the duplicated rows
   were measured in different numbers of samples, the row whose measured values average highest is now kept, even if it
   was measured in fewer samples. Not affected: MS-DIAL
   imports at their default identifier (their identifiers are unique), scripts that call the S4 method
   `resolveDuplicateFeatures()` (it already averaged the design's samples), and tables without a
   duplicated identifier or whose only numeric columns are the samples. The Quality Control summary's sample count and
   missingness, and the internal-standard means and CVs in Quality Control and in the normalisation's selection table,
   now also count only the design's samples. An MS-DIAL import showed one sample too many, and an identifier of 0 was
   counted as a missing value. Analyses recorded before this change replay with the earlier rule. A design sample that
   is missing from a table with a duplicated identifier, or is not numeric, is now refused with a message. (KIT-214,
   VAL-173)

 * Lipidomics and metabolomics, duplicated identifiers: the row measured in the most of the design's samples is now
   kept; among rows measured in equally many, the one with the highest average of its measured values; if still tied,
   the first in the table. A missing value or an intensity of exactly 0 counts as not measured, for the count and for
   the average, as at import (a zero can reach this step from a design folder read by Import Existing Design, or from an
   object built in code). Before (from KIT-214), the highest average alone decided, so a row measured in few samples
   could be kept over a row measured in all (2 of 6 samples averaging 210,000 over 6 of 6 averaging 150,000); in earlier
   releases the average also included numeric identifier and annotation columns. The kept row brings its own name and
   annotation. One more measured sample always wins, whatever the intensities: a complete low-level row is kept over a
   row missing in one sample. The rule applies to a duplicated internal standard as to any feature, and the kept row
   feeds the internal-standard normalisation; the S4 method `resolveDuplicateFeatures()` still keeps and renames
   duplicated internal standards. Analyses saved earlier replay their earlier choice. (KIT-258, VAL-254, VAL-284)

 * Proteomics enrichment: the background (universe) of each comparison is now the proteins tested in that comparison,
   those with a p-value in its differential-abundance table, on both the g:Profiler and the clusterProfiler routes.
   Before, it also held proteins that could not be tested (no value in a compared group, or none in the analysed
   samples), which can make a term look more or less enriched than it is (in a worked example, a term of 50 proteins
   none of which was untested, 300 of 3,000 proteins untested and lists of 150 drawn with no real change, a test at the
   5 % level called the term on 5.6 % of lists). Comparisons in which every protein was tested give the same results
   as before. Analyses recorded before this change replay with the earlier background, and their reports describe it
   (KIT-205).

 * Gene Ontology enrichment for organisms outside g:Profiler's set now calls a term significant by its
   Benjamini-Hochberg adjusted p-value over every term of 10 to 500 tested proteins, including terms with none of the
   listed proteins. The earlier flag, Storey's q-value over the terms with at least one listed protein, is still
   offered; in simulations at a cutoff of 0.05 it called terms on up to 42.9 % of random protein lists without parent
   terms and up to 22.9 % with them. Analyses recorded before this change replay with the q-value, unchanged (KIT-203).

 * Proteomics, MaxQuant, FragPipe, Spectronaut and Proteome Discoverer TMT: protein quantities are now
   log2-transformed without first adding 1. Adding 1 changed each value v by log2(1 + 1/v): 0.00014 at 10,000, 0.0014
   at 1,000, 0.14 at 10; a fold change of 10 against 80 was reported as 2.88 instead of 3. Measured on simulated data
   (2,000 proteins, two groups of five, 10 % of proteins changed by a factor of 2; 20 simulated data sets per setting):
   where typical values are near 10, fold changes were shrunk to 0.81 of their true size with the offset and 0.94
   without it; near 40, 0.96 and 1.00; from about 150 on the two agree. Low-abundance calls stay unreliable either
   way: in the lowest third of abundance, with values near 10, 14.5 % of the true changes were found with the offset
   and 8.4 % without it with RUV Automatic (5.2 % and 3.1 % with RUV skipped), and 65 % against 71 % of the calls
   there were false with RUV Automatic (50 % against 42 % with RUV skipped; the whole list's false share was 0.19
   against 0.17, and 0.05 against 0.04). The Benjamini-Hochberg procedure controls the false discovery rate of the
   whole list, not of an abundance stratum. The test used by default does not model the larger variance of log values
   at low abundance. On the package's five test data sets (values of 500 and above) no call changed (fold changes
   moved by at most 0.0001). Some Proteome Discoverer exports report signal-to-noise values, which are small; there
   the change is largest. A value of 0 is read as not measured (missing) and counted; for Spectronaut tables and for
   designs re-imported from files saved before 7 November 2026 this changes which values are tested. A negative or
   infinite value now stops the design step with a message naming the run. Saved projects keep their results; saving
   the design again applies the new transform, and a project whose design was saved by an earlier version says so
   once when it is opened. Sessions from versions before the session owner (filtered sessions adopted for DA) are not
   told. Scale normalisation (limma's two-colour M-value scaling) multiplies each sample's log2 values by a factor, so
   its result depends on the unit of the table on any data; on log2 values below 0 (values below 1) it also treats -2
   like +2, and a warning now says so when the data hold such values. Cyclic Loess and Quantile do not depend on the
   unit.

 * Proteomics (DIA, label-free, TMT): the protein missing-value filter ('Protein Intensity Filter', and the clean-up
   after RUV) now decides by counting missing values. Before, it compared each group's share of missing values with a
   percentage rounded to three decimals. With three samples per group and 'Min Replicates per Group' 2, one missing
   value of three (33.3333 %) exceeded the rounded 33.333 %, so at the tab's defaults only proteins measured in every
   sample were kept. The same happened for some other group sizes (for example 6, 7 or 11 samples with 1 required; 11
   to 14 with 2) and for three groups with 'Min Groups Required' 2. Group sizes whose allowed share is exact or rounds
   up (for example 2, 4, 5, 6, 7, 8, 9 or 10 samples with 2 required) give the same results as before. In simulated
   data (KIT-185's generator with no unwanted variation and no RUV, 2 groups of 3, 3,000 proteins, R = 100 draws per
   condition) the filter now keeps, at 5 %, 10 % and 25 % value-dependent missingness, 2,838, 2,668 and 2,086 proteins
   instead of 2,442, 2,060 and 1,261; the differential analysis finds 53, 81 and 110 more proteins (the share of truly
   changed proteins found rises from 0.65 to 0.73, 0.55 to 0.68 and 0.33 to 0.51), with the false discovery proportion
   unchanged at about 0.05 for the whole list (among the newly kept proteins about 6 to 8 % of the proteins called
   were false; a follow-up simulation on new draws, pooled over 2, 4 and 5 groups of 3 and 3 groups of 4, traced this
   higher share to lower power among them (truly changed proteins found 0.61 against 0.80 among the proteins kept under
   both rules), while unchanged proteins among them reached p below 0.05 about as often (5.1 % against 5.0 %, at most
   3.4 % more often), except the few that hold a value at or below the intensity threshold (2.5 times as often; about 2 % of them, 15 % with four groups of three and 5 % of values missing): about a factor of 1.5 of this came from the filter counting those values as missing while the test uses them (since changed, see the bullet on the protein missing-value filter in this section), and the rest appears even without a filter, because holding such a value marks proteins whose spread the test underestimates (KIT-211, simulated; pooled over ten settings; the filter's own factor is 1.4 to 2.2 in the individual settings outside the two-groups-of-three design, where it is not resolved; KIT-280); it also appears, at about half the size, when the same share of values is missing at random (KIT-197));
   these are simulated figures, and the size on real data is not yet measured. Designs with unequal group
   sizes keep the rule of the largest group, as before, so a smaller group can pass with fewer values than 'Min
   Replicates per Group' (for example one of three when the largest group has six). Analysis records made before this
   version replay with the earlier rule; each step of a record replays with the rule it was made with. In an analysis
   record, the protein intensity filter and normalisation steps made with this version list the fixed parameter
   'missing_value_comparison = counts'; a step without it was made with the earlier rule. A session saved before this
   version and continued after it applies the new rule from its next missing-value step. The peptide intensity
   filter's percentage-only call (deprecated) reads its percentages the same way. The proteomics reports now say that
   a protein failed a group when its share of missing values exceeded the allowed share, and was kept when the share
   of groups it failed did not exceed the allowed share; they said 'or more' and 'at most' of the rounded percentages.
   (KIT-187, VAL-71)
 * Integration enrichment of a factor against KEGG and Reactome pathways now uses a correlation-adjusted test by
   default (limma's camera on each feature's regression on the factor, allowing for the correlation measured between
   a pathway's features, on the features measured in every biological sample; of several features on one compound
   identifier, the one with the largest mean value is kept). The pre-ranked test used before (GSEA on each feature's
   correlation with the factor) assumes features are independent, which gives p-values that are too small for
   pathways whose features vary together; it stays selectable, with that assumption stated. Existing scripts that call
   `integrationEnrichFactor()` without naming a test now get the new test and different p-values (the size of the
   change is given by the check on simulated data below; on the synthetic test corpus, 40 pathways of randomly chosen
   measured features were called by neither test). In a check on simulated data shaped like a 12-sample study, on the
   main factor, unrelated sets whose features vary together at a correlation of 0.3 were called at the 5 % level by
   the earlier test in 13.5 % (sets of 5 to 10 metabolites) to 43.0 % (sets of 10 to 100 genes) of cases and by the
   new test in at most 0.6 %. Over every kind of unrelated set checked, the new test called at most 4.4 % on the main
   factor and at most 6.6 % against values unrelated to the data, except sets made only of the most variable features
   (up to 10.1 %); on weaker factors both tests call unrelated sets of the model's features too often (the new test up
   to 12.8 %, the earlier one up to 60.1 %). To get the earlier test, pass `overrides = list(test = "gsea")`; its
   results are unchanged. In the Enrichment tab the new test is pre-selected. Results made before this change keep their test when replayed. Every
   KEGG and Reactome summary now carries a caution (the factor was learned from the same data, so the results are
   exploratory) and the factor's variance explained in the data set. STRING is unchanged and ignores the setting.
   Further test options follow in KIT-191 (VAL-85 (2)): the correlation-adjusted test with negative correlations
   floored, a permutation test and the pre-ranked test, each shown with its measured false-positive rate and power from
   this check.

 * Proteomics enrichment for organisms outside the 13 served by g:Profiler: Gene Ontology sets now include each
   term's more specific terms (parent-term propagation over is a, part of, regulates, positively and negatively
   regulates, as g:Profiler does; is a and part of only is available to scripts as an option). Terms that had fewer
   than 10 measured proteins can now be tested, terms with more than 500 drop out, and parent terms of significant
   terms tend to be significant too. The three top-level terms are not tested. `processEnrichments()` propagates by
   default (`go_propagation = "is_a_part_of_regulates"`; `"none"` gives the previous sets). Analysis records made
   before this version replay without propagation; records made with this version need this version or later. GO
   identifiers that the installed GO release does not contain are counted and reported. Proteins annotated only to
   the three top-level terms leave the background on such a run; their number is recorded. Measured on one proteome,
   the reviewed E. coli K-12 entries of UniProt 2026_04 (4,024 annotated proteins, the background for every setting),
   with synthetic lists, 20 per scenario, the same lists for none, is a and part of, and the five relations: 314,
   1,242 and 1,249 terms in the testable range (10 to 500 annotated proteins); median significant terms (q-value
   below 0.05) for lists made of half of a specific, a mid-level or a broad process term's proteins plus as many
   random proteins 1.5, 20 and 19; 10, 53.5 and 46.5; 12.5, 129.5 and 129. With parent terms the planted term was
   significant in 20 of 20 lists in every scenario; without them the specific and the broad term are not tested at
   all (too few directly annotated proteins) and the mid-level term was significant in 20 of 20. Random lists: median
   0 significant terms; under each setting 1 of 20 lists had a term significant by q-value (by Benjamini-Hochberg 0,
   1 and 1 of 20); without parent terms that list had 120 of its 156 tested terms significant by q-value and none by
   Benjamini-Hochberg, with parent terms 4 by either. These counts describe this proteome and these lists; they are
   not estimates of power or of the false-discovery rate (1 of 20 is compatible with any rate from 0.1 % to 25 %).
   (KIT-173, VAL-65)
 * Proteomics reports: for the 13 organisms served by g:Profiler, the enrichment paragraph now describes g:Profiler.
   It described clusterProfiler with Benjamini-Hochberg correction, because the report did not recognise the recorded
   method. The correction applied is named from the analysis record. On both routes the fold-change bullet now states
   the cutoffs applied (it gave the down cutoff with the wrong sign, or said no cutoff was applied when only the down
   cutoff was set). No result changes. (KIT-173)
 * Proteomics enrichment for organisms outside the 13 served by g:Profiler: the `geneID` cells of the result tables
   now list their proteins alphabetically. Before, the order inside a cell was set by the R process (enrichit's hash
   set over `Rcpp::unique()`, ordered by memory address), so a replay could list the same proteins in another order. No
   number changes: counts, set sizes, ratios, p-values, q-values and the sets themselves are unchanged. (KIT-173,
   VAL-61)



 * Lipidomics and metabolomics normalisation: the log2 step is now plain log2(x) by default; before, it was
   log2(x + 1), with the offset described as protecting zeros. Since KIT-118 the import already reads every zero as
   not detected (missing, not imputed) and refuses negative values, so the offset protected nothing; its only effect
   was on positive values, and it depended on the unit of the table: a value v moved by log2(1 + 1/v) (1.44e-4 at
   v = 10,000, 0.0014 at v = 1,000, 1 at v = 1), and a true two-fold change between 0.1 and 0.2 was reported as
   0.126 instead of 1. After this change the log step is unit-equivariant (multiplying a table by a constant shifts
   every log2 value by the same amount). Intensity tables (values of 10,000 and above) change by at most 1.44e-4 log2;
   concentration tables with values near or below 1 change materially, and their earlier fold changes were compressed
   toward 0. Through the default normalisation with RUV-III Automatic, results on such tables change far more than
   the log step alone: on two simulated concentration tables with no true difference between the groups (one data
   set each), 165 and 0 features were called significant with the offset and 16 and 37 with plain log2, all of them
   false. The RUV-III Automatic and Manual modes and the Scale option depend on the unit of the table (a change of
   unit alone changed the significant calls in 20 of 20 simulated data sets) and are followed up separately. The
   "Offset for zeros" field is removed from the normalisation tab. A project whose record used an offset
   replays with that offset unchanged, and the tab says so. Called directly, `logTransformAssays()` now defaults to
   offset 0: a value of 0 or below, or a value that is not finite, becomes missing and is counted in one warning
   (class `omics_log2_nonpositive`); an offset above 0 runs the earlier transformation unchanged; an offset below 0 is
   refused (class `omics_log2_offset_invalid`); an error of the transformation now stops (class `omics_log2_failed`)
   instead of returning untransformed values labelled as log2.
 * Statistical position, stated: zeros in these tables are often values below a detection limit. They are read as
   not detected and not imputed, so a feature is tested only where it was measured (limma on the available values),
   and a fold change can be underestimated when values fall below the detection limit in one group; a feature with
   no value in one of the compared groups is not tested, and the differential analysis summary now counts these
   ("Not tested (no value in a compared group)"). No variance-stabilising transform (generalised log) is offered; the
   test models variance against mean level (limma-trend with robust hyperparameters). Unchanged: a table that is
   already on the log scale is logged again, and tables with negative values are refused at import.
 * The `scale` between-sample option is limma's two-colour M-value scaling (`limma::normalizeMedianAbsValues`): it
   divides each sample's log2 values so that their median absolute value is the same in every sample, so its result
   depends on the unit of the table, and on log2 values below 0 the absolute value treats -2 like +2. It stays
   selectable; when it runs on log2 values below 0, the normalisation log and a notification now say so. Cyclic
   Loess and Quantile do not depend on the unit.
 * Lipidomics and metabolomics filtering figures on log2 values: a value is counted as detected when it is not
   missing, and the step's missingness counts missing cells only (before, a log2 value of 0 or below, that is a
   measured value of 1 or below, was counted as not detected). On intensities a zero still counts as not detected.
 * The interactive volcano draws a sample's missing value at 0 (it cannot draw missing values); it now says so when
   the assay holds missing values.



 * Label-free (MaxQuant, FragPipe, Spectronaut) and TMT (Proteome Discoverer) analyses now go through the
   protein-level quality control that DIA analyses use. After the design is saved, the step guide moves to Quality
   Control, which has four steps: Accession Cleanup, Protein Intensity Filter, Duplicate Removal and Protein
   Replicate Filter. The guide moves on to Normalization once the Protein Replicate Filter has been applied.
   Normalization can still be opened earlier, and then shows a warning that the quality control steps are not
   complete. Before this change, the app marked quality control as done as soon as the design was saved, so an
   analysis that followed the step guide normalised every protein of the imported table. With RUV at its default, the
   only proteins removed before testing were those failing the missing-value rule in every group; with RUV skipped,
   none. Results made by following the step guide can therefore change. A protein is now tested only if at least two
   groups each have at least two values above the lowest 1 % of all intensities (for groups of equal size). Protein
   identifiers follow the accession the clean-up chooses. Normalisation, RUV and the test are computed on the
   filtered table. With RUV at its default, the clean-up after RUV now applies the same rule to the corrected values,
   so it can remove a few more proteins. On the package's test data (one simulated data set per format: 400 proteins,
   two groups of five, 2 % to 8 % of values missing at random; 40 proteins with a true difference), with RUV at its
   default: proteins tested 398 to 392 (TMT), 398 to 394 (MaxQuant), 397 to 393 (FragPipe); significant at q < 0.05,
   20 to 18 (TMT; 17 to 16 of the 40 true differences, 3 to 2 of the 360 others), 16 to 18 (MaxQuant; 15 to 15, 1 to
   3), 25 to 25 (FragPipe; 22 to 22, 3 to 3). With RUV skipped: proteins tested 400 to 397, 400 to 397 and 400 to
   396; significant 19 to 18 (18 to 17 true, 1 to 1 other), 17 to 16 (16 to 15, 1 to 1) and 25 to 22 (24 to 21, 1 to
   1). Each figure comes from that one data set: a change of one to three proteins is not a measured change in power
   or in the false-discovery rate, and a protein the filters remove counts as not significant. Real data usually have
   more missing values, mostly in low-abundance proteins, so the filters can remove a much larger share. The Quality
   Control tab shows the number of proteins left after each step. Projects and analysis records made before this
   change are not altered; replaying a record repeats the steps it recorded.


 * MaxQuant import: contaminant protein groups are now removed from proteinGroups.txt files written by MaxQuant 1.4
   and earlier, which name the column `Contaminant` instead of `Potential contaminant` (the column is `Potential
   contaminant` from MaxQuant 1.5.2.8 at the latest); before, these rows were kept although 'Filter contaminants' was
   ticked (44 protein groups in the Cox et al. 2014 benchmark, PXD000279, 22 of them sharing a human accession such
   as keratin or actin with a contaminant entry and removed whole, as MaxQuant instructs). Reports generated before
   this change from such files stated that contaminant rows had been removed; they had not. Until a later change
   corrects it, the label-free report still states this removal when 'Filter contaminants' is unticked or the file
   has no contaminant column. The rows removed per flag are now logged. Existing projects are not changed; import the
   file again to apply the correction. On spike-in standards whose proteins overlap MaxQuant's contaminant list, such
   as UPS1 and UPS2 (gelsolin, serum albumin, transferrins), this rule can remove true analytes; untick 'Filter
   contaminants' to keep them, which also keeps the reverse (decoy) rows.

### Distribution

 * MultiScholaR now opens normally when it is started from a shell that an editor extension or a coding agent
   opened; before, it closed at once without a window. (Linux and Windows.)
 * Help, About names the commit of the analysis code that was installed, beside the commit the installer was built
   from. Reports and analysis records made with the installed application name the same commit; before, they named
   none.
 * The R Markdown workbooks (five for DIA proteomics, two for metabolomics and the multi-omics integration workbook)
   are no longer installed with the package, and the application no longer copies them into projects. Each proteomics
   and metabolomics workbook stopped with an error at one or more steps against this version. Copies already in a
   project's `scripts` folder are kept and are no longer replaced when the project is opened. The workbooks are kept
   in the source repository under `archive/workbooks/` for a later version, with the set-up script `project_setup.R`,
   which downloaded them; that set-up route is withdrawn. The integration functions used by the integration workbook
   (`integrationFindInputs()` to `integrationReplayProject()`) remain available for scripted use; their limitations
   are in `?integrationTrainModel` (KIT-234).
 * 'Push to GitHub' is no longer offered in the installed application (KIT-245). In R, the button and
   `pushProjectToGithub()` need the git program and the project's `<project id>.Rproj` file and use the one R
   Markdown file in the project folder; with no R Markdown file they say so, and with several (for example after
   reports of two omics in one project) they ask in the R console when R runs interactively and otherwise stop with an
   error. They send the omic's scripts folder, which holds copies of the input files (lipidomics, metabolomics,
   transcriptomics) or the saved session with its data (proteomics).


## MultiScholaR 0.9.0 (staging)

First staging build with every omic in the distributable (Linux and Windows) and the multi-omics integration module (MOFA2) behind its gate; versions 0.9.0.x follow per larger feature, 1.0.0 at acceptance of the JPR paper.

## Development version (before 0.9.0)

### Scientific changes

 * Lipidomics and metabolomics differential abundance: technical replicates declared in the design
   (several runs of one biological unit, the design step's `tech_rep_group`) are now fitted with the
   biological unit as a block (`limma::duplicateCorrelation`, then `lmFit(block, correlation)`; limma
   User's Guide 11.3), the rule proteomics already applies. Before, each injection was tested as an
   independent sample, which made P-values too small (null rate 0.16 at a nominal 0.05 on duplicated
   injections; at most 0.075 now). The DA record names the model (`block_reason`,
   `uses_duplicate_correlation`). Designs without technical replicates give the same results as before.
   The RUV-III replicate structure of these omics is unchanged here.
 * Transcriptomics: technical replicates declared in the design are summed per biological unit at the
   design step (`edgeR::sumTechReps`; edgeR User's Guide 4.9.1), before the expression filter, TMM, RUVs and
   the edgeR QL test, which takes no block. Before, each library was tested as an independent sample (null
   rate 0.29 at a nominal 0.05 on duplicated libraries through the route; at most 0.075 now). On such designs
   the samples are now the units (named by `tech_rep_group`), the summed runs are recorded with the design
   state, results no longer equal the notebook on library counts, and the RUVIII export no longer offers a
   technical-replicate M. Designs without technical replicates are unchanged.
 * A design whose every group is one biological unit measured more than once is refused in every omic: no
   biological replication. Proteomics, lipidomics and metabolomics stop the differential analysis with an error
   (class `omics_da_no_biological_replication`) naming the groups; before, the runs were tested as independent
   samples. Import, design saving and normalisation are unchanged.
 * Transcriptomics design check: a group needs two biological units, as in every omic. A group of one unit
   sequenced twice (two libraries, one `tech_rep_group`) is now refused at save; before, it passed as two samples.
 * Lipidomics and metabolomics differential abundance: an error on one assay is no longer dropped silently.
   `runLipidsDA` and `runMetabolitesDA` name the failed assay in `failed_assays` with a warning and keep the
   other assays, and stop when every assay failed; the DA tab records and warns about a failed assay fit.
 * DIA-NN import: a precursor quantity of exactly 0 (a precursor DIA-NN did not quantify) is now read as a
   missing value in both quantity columns (`Precursor.Quantity` and `Precursor.Normalised`),
   with a notice of the count per column, as the LFQ and TMT readers already did. Before, a 0 counted as an
   observed value in the peptide rollup and lowered the technical-replicate imputation's mean. A negative
   or infinite quantity now refuses the import. Results change only for reports that contain zeros.
 * Lipidomics and metabolomics import: an intensity of exactly 0 in a sample column (a feature the vendor
   software did not detect) is now read as a missing value, with a warning of the count per assay, as
   proteomics does. Before, a 0 was kept as a measured intensity. A negative intensity now refuses the
   import. Transcriptomics counts keep their zeros. Results change only for tables that contain zeros.
 * Enrichment through g:Profiler (`processEnrichments()`): the custom background ids are now stripped of a
   colon suffix as the query ids always were (`P12345:iso1` is read as `P12345` in both). Before, the
   background kept the suffix, so such a query id was missing from its own background. Results change only
   for ids that contain a colon; standard UniProt accessions and gene names are unchanged.
 * `runReactomeEnrichment()`: the organism name is now matched in full, ignoring case, against the species of
   the Reactome mapping file, and a name that matches no species (or several) stops with an error that
   lists the supported names. Before, the name was matched as a substring and the first hit taken
   ("saccharomyces" picked one of two yeasts), and an unmatched name fell back to *Homo sapiens* without
   notice. Results change only where the name given was not a species' full name.
 * Transcriptomics RUV (KIT-129): three designs and a mode without RUV are available to the RUV step beside
   today's grid (the kernels only; no screen offers them yet and no default changes). The factors are
   estimated on upper-quartile normalised counts (`EDASeq::betweenLaneNormalization(which = "upper")`, the
   RUVSeq vignette's usage) by `RUVSeq::RUVs` with every gene as a control and the groups as replicate sets,
   or by `RUVSeq::RUVg` with a supplied list of control genes or with the genes outside the 25% most
   significant of the first test of the groups. The factors enter the edgeR model and the test reads the
   filtered counts, as today; the display matrix for figures and export is still `removeBatchEffect` with
   the factors. The number of factors k is given to the step with the rule that produced it; a k of 0, or the
   mode without RUV, fits `~ 0 + group` and leaves the display matrix uncorrected. A k the data cannot carry
   is refused, never reduced (RUVSeq itself returns fewer factors without notice). A supplied list is taken
   once per id and in the matrix's gene order, as are the first test's controls; an id that is NA or empty is
   refused, every id not found among the filtered genes is warned of, a list with fewer than two genes found
   is refused, and the sha256 of the sorted list is recorded (`ruv_control_list_sha256`). Today's grid, when it is computed, refuses a request that also carries a
   parameter of these designs (`trx_ruv_grid_declared_parameters`) instead of dropping it. Today's design (the grid's
   controls and k, RUVs on the filtered counts) is the default and every result is as before.
 * Proteomics RUV-III correction (`ruvIII_C_Varying()` for protein data, and the adjusted matrix of the
   DIA_LIMPA route): each protein keeps its mean abundance. Before, the corrected values of a protein were
   shifted by a constant that depended on its loadings (a median of 27 log2 on one synthetic DIA dataset).
   Differences between samples within a protein are the same as before in the classic correction. On the
   DIA_LIMPA route the factors are now computed from controls centred on their means, so the factors, the
   adjusted matrix and the results that use them change. Abundance-dependent steps after RUV can change:
   the low-intensity filter that follows the classic correction may now remove a different protein.
   Lipidomics, metabolomics and the peptide method are not changed.
 * RUV, the number of unwanted factors k (KIT-129): an estimated count is available to the RUV step of every
   omic (the kernel only; no screen offers it yet and no default changes). It is `sva::num.sv()` (method "be",
   20 permutations, a fixed and recorded seed) on the features observed in every sample: the groups are
   removed, and a component of the residuals is counted while at most 10% of the permutations reach its share
   of the residual variance. `sva` is a suggested package; without it the estimate is refused with the reason
   and k has to be given, never replaced by another rule. The estimate is also refused when fewer than 20
   features are observed in every sample or the samples leave fewer than two residual components; a count
   of 0 means no RUV for the run, with a notice. A k above what the design can carry (samples minus replicate
   sets, a residual degree of freedom beside the groups, fewer factors than controls) is refused, not
   reduced. The estimate has its own diagnostic plot (observed share of residual variance per component
   against the permutation null, the count marked). Today's rule on the canonical-correlation plot is
   unchanged and stays the rule of today's designs; it is not defined when all features are the controls.
   The estimate draws under a fixed and recorded random-number kind, so it does not depend on the session's
   `RNGkind()`; a sample without a group and a single group are refusals with their reason; a given k is
   used whatever error the estimate raises, the reason recorded. The count removes the groups only: on a
   design with declared technical replicates its record says so (`technical_replicates_ignored`).
 * DIA_LIMPA RUV covariates (KIT-129): the control rule and the rule for k are now parameters of the step
   (the kernel only; no screen offers them yet and no default changes). Besides today's sweep (the limpa
   script's rule: the least significant proteins as controls, k from the canonical-correlation plot), the
   step can take all proteins as controls, a supplied list of control proteins, or the proteins outside the
   25% most significant of a first test of the groups (`limpa::dpcDE` without RUV, the F test of the
   differences between the groups); k is the estimated count, today's estimate where a separate control set
   exists, or a given number. These designs depart from the limpa script; they run in the covariates mode
   only, the quantified matrix is unchanged and the factors enter the `dpcDE` model as today. Declared
   technical replicates stay RUV-III's replicate sets. When the estimated count is 0, or the data cannot
   give a k, the run has no RUV and says why. With the defaults every result is as before.
   Such a run is recorded as one: mode `none` and `ruv_applied = FALSE` in the product, the state and the
   commit, with the reason; no percentage, controls or control count are given as used, and the integration
   input labels its matrix `normalised`. A declared run's commit names its control rule, its control count,
   k and the rule that gave it; the sweep's own record, when the sweep gave k, is kept apart
   (`ruv_result$k_sweep`). Supplied control ids that are not in the protein table raise a warning with the
   matched and listed counts. Today's declaration refuses a request that carries a rule parameter.
 * DIA_LIMPA differential abundance (KIT-129): a model that leaves no residual degree of freedom (the
   formula's terms and the RUV factors against the samples) is refused with a message that names k, instead
   of failing inside the fit with "NA/NaN/Inf in 'y'".
 * Proteomics automatic RUV parameters (`findBestNegCtrlPercentage()`): the number of factors k is now chosen
   among the values up to the sample-size limit (`max_acceptable_k`). Before, the limit was applied only to
   the penalty, and a larger k could be returned. Results change only where the canonical-correlation curve
   pointed above the limit.
 * Classic proteomics (DIA with IQ, LFQ, TMT) can account for RUV in the test itself (KIT-126): the
   differential-abundance model reads the normalised, uncorrected matrix with the RUV-III factors as
   covariates, the groups as replicate sets and every protein as a negative control. The factors are
   computed on the proteins observed in every sample (validated to 25% missing values); the RUV-III-C
   corrected matrix is still produced for figures, export and integration. Every protein of the normalised
   matrix is tested, also the few that RUV-III-C cannot correct: those are named with the result and have no
   corrected intensity. The test is refused, with the reason, when the samples left cannot carry the model. The number of factors k is the
   automatic sweep's estimate, reduced to what the samples and complete proteins can carry, or the value
   given; its source is recorded with the result. The design is available to the normalisation step
   (`ruv_design = "groups_all_features"`) and is not selected by default or from the application yet: every
   result is unchanged until it is chosen. Today's design (the corrected matrix tested) stays as it is.
 * Lipidomics and metabolomics RUV: a second design is available to `runLipidsDA()` and `runMetabolitesDA()`
   through the new argument `ruv_factors` (the kernel only; no screen offers it yet and no default changes).
   The RUV-III factors are computed per assay from the features observed in every sample, with the groups as
   replicate sets and either all those features or a supplied list (internal standards) as controls, and the
   differential test reads the uncorrected values with the factors in the limma model instead of testing the
   corrected matrix. Supplied controls are not tested; a feature with too few values to estimate the
   factors' coefficients is not tested and is named in the result; a feature with no value in one whole group
   is tested between the groups where it is observed and listed as not observed in that group. The number of
   factors has no default: it is given, or (with supplied controls only) taken from the automatic sweep and
   limited by the sample-size limit, and is recorded with its source. An assay whose factors cannot be
   computed is analysed without RUV, with a warning; a model left without a residual degree of freedom, or the
   corrected object given together with the factors, stops. The corrected matrix of this design
   (for figures, export and integration) keeps each feature's mean abundance. Without `ruv_factors` every
   result is as before: `ruvIII_C_Varying()` for lipid and metabolite data is not changed and still shifts
   each feature by a constant (KIT-224 later removed the shift; see the unreleased section).

### Other changes

 * The fast DIA_LIMPA engine (`fastlimpadpc`) is pinned at fast_limpa_dpc 0ad8c527 (KIT-157), which compiles its
   Rust core for the x86-64-v3 baseline (AVX2, FMA) instead of the building machine's CPU
   (`-C target-cpu=native`). A Linux bundle built on an AVX-512 machine no longer stops with "illegal instruction"
   on CPUs without AVX-512. Windows builds had no CPU flag and are unchanged.
 * The managed worker no longer needs systemd (KIT-131). A managed application (the internal launcher a desktop
   shell starts R through) runs each heavy step as a child process of the application where systemd is absent (Windows, or Linux without `systemctl`), or when the
   option `multischolar.workflow_launcher = "process"` is set. The worker keeps the per-step deadline, stops with the
   application and with its whole process tree, and returns its result the same way. Without systemd there is no
   memory limit on the worker and no memory measurement (KIT-431 later added one on Windows; see the unreleased section). Linux with systemd is unchanged. `processx (>= 3.9.0)` and `ps`
   are now declared imports (both were already installed through `callr`).
 * The packaged desktop application (KIT-134) has its own entry, `runPackagedApplication()` (internal), which the
   bundle's shell starts. It takes the launcher the shell's start-up probe chose and tries, in order: the systemd
   worker; the plain launcher, after one trial child process; the application inside the entry's own R process. It
   tells the shell on one `MSR-LAUNCHER` line which launcher runs and why, stops R when the shell is gone, and never
   installs or downloads anything. Under systemd, a unit started from inside the bundle now also receives the bundle's
   `RHOME`, `LD_LIBRARY_PATH`, library, Python, pandoc, `PATH` and locale; outside a bundle the unit's arguments are
   unchanged. `later` is now a declared import (it was already installed through `shiny`).
 * `fastduckdb (>= 0.2.0)` is now a declared import (it was in Suggests). The lipidomics and metabolomics intensity
   filter, the DIA precursor rollup and the direct table writer need it, so an installation without it could not run
   those steps. The pinned source is unchanged (DESCRIPTION's Remotes). No function or result changes.
 * The on-disk state owner compares paths with forward slashes on every platform, so its containment checks no longer
   refuse valid project paths on Windows. Nothing changes on Linux or macOS.
 * Windows: a session archive written without GNU tar (every DIA session export, and the archive refresh of the Summary
   save) no longer leaves a full copy of its files in the temporary folder. The staging folder was removed while it was
   still R's working directory, which Windows refuses (KIT-156, D-1). The archive itself is unchanged.

## Version 0.5.0 (Release Candidate)

This release candidate captures the large janitor-branch stabilization campaign:
substantial de-monolithing of oversized GUI and helper modules, parity auditing
against the pinned `main` baseline, coverage-backed verification across the refactor
surface, and a correctness-focused audit of automatic RUV parameter selection.

Final promotion from release candidate to stable release is intended to follow the
remaining end-to-end GUI suite validation across the default proteomics,
metabolomics, and lipidomics workflows.

### Architecture, De-Monolithing, and Helper Extraction

The codebase underwent a broad stabilization pass focused on reducing god modules,
surfacing hidden logic, and making wrapper behavior auditable.

-- Wrapper and module families stabilized
 * Proteomics wrappers and workflows were stabilized across import, design, builder,
   normalization, QC, enrichment, and summary flows.
 * Metabolomics wrappers and workflows were stabilized across import, QC,
   normalization, differential abundance, design, and summary flows.
 * Lipidomics wrappers and workflows were stabilized across import, QC, design,
   normalization, differential abundance, and summary flows.
 * Shared infrastructure was stabilized in the general file-management and plotting
   families, alongside S4 object surfaces in proteomics, peptide, metabolomics, and
   lipidomics code paths.

-- Functions-within-functions reduced
 * Refactor work lifted implicit nested logic into named helper surfaces where
   possible, making behavior easier to test, replay, and compare against the
   baseline branch.
 * Legacy wrapper shells and helper families were reorganized into explicit bundle
   seams so behavior could be reviewed at the contract, helper, and lineage level
   rather than only as monolithic files.

### Refactor Fidelity, Parity, and Coverage Campaign

This branch was not treated as a cosmetic refactor. It was audited against a pinned
`main` baseline and then driven through a dedicated fidelity workflow.

-- Closeout and parity gates
 * The integrated refactor closeout reported `proven parity: true` against pinned
   baseline `main@326c049`.
 * Surface, manifest, behavior, contract, and high-severity gates all passed in the
   latest closeout run.
 * Open exceptions closed to `0`, with `0` high-severity open exceptions at closeout.

-- Bundle- and contract-level verification
 * The fidelity bundle map covered `233` bundles spanning wrapper entrypoints, helper
   surfaces, S4 method surfaces, and lineage families.
 * The latest targeted coverage probe executed `1161` tests across `124` test files
   and recorded `55983 / 70076` covered lines (`79.9%`) in the audited target set.
 * Coverage evidence recorded `233` passing bundle gates, `227` bundles explicitly
   justified by tests, `0` low-coverage bundles, and `0` regressed bundles.

-- Per-omic coverage characterization added
 * Coverage characterization was added for metabolomics normalization, import, and
   differential abundance lineages.
 * Coverage characterization was added for proteomics import and design-builder
   lineages.
 * Coverage characterization was added for lipidomics normalization, differential
   abundance, and design-builder lineages.

### Automatic RUV Parameter Optimization — Integrity Audit and Corrections

This release candidate completes a correctness overhaul of automatic RUV-III-C
parameter optimization across the omics pipelines. **Automatic-mode results may
differ from previous versions for the same dataset.** Manual mode semantics are
intended to remain unchanged.

-- Audit scope and outcome
 * Automatic RUV behavior was audited across proteomics, peptide, metabolomics, and
   lipidomics implementations.
 * The audit verified multiple correctness defects in shared K-selection logic,
   objective alignment, percentage-search behavior, and peptide optimization flow.
 * The branch includes the follow-through fix sequence plus a regression matrix and
   release-gate pass dedicated to the RUV work.

-- Automatic K selection (`findBestKElbow`)
 * K selection now uses a first-plateau rule instead of argmax-style winner
   selection. The optimizer chooses the smallest K whose separation score lies
   within 5% of the best observed value, favoring the earliest stable correction
   level over late, marginal gains.
 * Shared K-selection, scoring, and curve-alignment logic were hardened so the
   optimizer behaves deterministically and the selected K is consistent with the
   actual comparison curve being evaluated.
 * `findBestK()` is deprecated in favor of `findBestKElbow()`. The legacy entrypoint
   delegates and emits a deprecation warning.

-- Proteomics automatic mode
 * Proteomics automatic optimization now uses deterministic tie-breaking and richer
   optimization traces, improving reproducibility and post-run diagnostics.
 * Shared scoring updates reduce ambiguity when multiple candidate settings produce
   near-identical separation behavior.

-- Metabolomics and lipidomics automatic mode
 * Automatic mode now genuinely searches the user-requested percentage range. Each
   candidate percentage is evaluated as a whole-object optimization step instead of
   silently collapsing to `percentage_max`.
 * This change aligns actual behavior with the documented automatic-mode contract and
   removes the previous "single-point search disguised as optimization" behavior.

-- Peptide automatic mode
 * Peptide automatic optimization now evaluates candidates with the full
   `ruvCancor()` objective rather than the `ruvCancorFast()` surrogate during winner
   selection.
 * This reconciles the optimizer with the objective used to interpret the final
   result and reduces the chance of selecting controls on one scoring regime and
   applying them under another.
 * `ruvCancorFast()` is deprecated for optimizer selection use.

-- Deprecations and user-facing behavior
 * The `weighted_difference` separation metric is now deprecated because it pushes
   high-K selection in the opposite direction from the composite score penalty.
 * UI labels and documentation now identify deprecated RUV choices explicitly.
 * Workbook and release documentation were updated to describe the corrected
   automatic-mode behavior and its implications for result comparability.

### Documentation and Release-Engineering Cleanup

-- Documentation refresh
 * Manual documentation was reorganized into `docs/manual/`, replacing the previous
   root-level `HowTo/` placement.
 * RUV release notes, workbook text, and deprecation language were refreshed to
   match current optimizer behavior.

-- Repository hygiene
 * Local workflow artifacts, refactor audit outputs, development planning material,
   `renv/`, `renv.lock`, and local workbook scratch content were moved out of Git
   tracking and into ignore rules where appropriate.
 * This keeps the repository focused on source, docs, and releasable assets rather
   than machine-local refactor state.

## Version 0.4.1.2

-- All Modules & Infrastructure
 * Project-wide relicensing to **LGPL v3.0** for open-source compliance
 * MultiScholaR Launcher scripts now correctly skip branch selection when started in `--local` mode
 * Standardized differential abundance parameters (using `da_` prefix globally)
 * Fixed numerical parsing errors where q-value thresholds were incorrectly evaluated during Volcano plot generation
 * **New Feature**: Added a "Sanitize Sample Names" option in the **Setup & Import** step across all pipelines. This uses `janitor::make_clean_names()` to proactively clean sample IDs (e.g., "Sample-A!" -> "sample_a") at the point of entry for better compatibility.
 * Standardized composite QC figure generation across all modules to use the `savePlot()` framework, ensuring simultaneous `.pdf`, `.png`, and `.rds` exports.

-- Proteomics
 * improved interactive volcano plot
 * Parquet format input
 * Peptide filtering - Group-aware peptide intensity filtering instead of % of samples higher than intensity theshold filtering
 * General bug fixes and refactoring
 * Included functions for peptide-base missing values imputation using the `limpa` R library
 * **Robust IQ Rollup**: Implemented internal sample aliasing and dynamic design matrix filtering to prevent name mangling and handle samples dropped during quality filtering.

-- Metabolomics
 * improved interactive volcano plot
 * Fixed a design matrix creation bug related to sample assignment indexing
 * Improved composite QC figure generation using `savePlot()`.

-- Lipidomics
 * improved interactive volcano plot
 * Improved composite QC figure generation using `savePlot()`.

## Version 0.4.1.1

### Heatmap Visualization Improvements

#### Standardized Heatmap Saving

- **Manual Save Requirement**: Heatmaps are now saved manually via a new "Save Heatmap" button in the Heatmap tab, rather than automatically during DE analysis. This allows users to fine-tune clustering and aesthetics before exporting.
- **Warning Banner**: Added an informative banner to the results tab in all omics modules (Proteomics, Metabolomics, Lipidomics) to remind users that heatmaps must be saved manually.
- **Reproducibility Artifacts**: The save function now generates:
  - High-resolution `.png` and `.pdf` images.
  - A `_heatmap_methods.md` file documenting the exact parameters used (clustering method, distance metric, etc.).
  - A `_clusters.csv` file containing the cluster membership for every molecule in the heatmap.

#### Enhanced Clustering Options

- **Tree Cutting**: Added explicit "Tree Cutting" controls to the heatmap UI, allowing users to define clusters by:
  - **K Clusters**: Arbitrary number of clusters.
  - **Height Cutoff**: Dendrogram height.
  - **Dynamic**: Dynamic tree cutting (if available).
- **Cluster Summary**: Added a "Cluster Information" panel that displays the size and members of each cluster interactively.

#### Summary Report Integration

- **Automated Copying**: Updated `copyToResultsSummary` path management to ensure that manually saved heatmaps in `publication_graphs/Heatmap` are automatically included in the final "Publication Figures" export directory.

## Version 0.4.1 (Previous Stable Release)

### Major Feature: Lipidomics & Metabolomics GUI Integration

This release marks a significant milestone, introducing full GUI support for both Lipidomics and Metabolomics workflows, bringing them to parity with the existing Proteomics pipeline.

#### Comprehensive Workflow Chain

Both Lipidomics and Metabolomics now follow the standard MultiScholaR analysis chain:
**Import -> Quality Control -> Normalization -> Differential Expression -> Enrichment -> Reporting**

#### Data Structures & S4 Classes

- **New S4 Classes**: Introduced `LipidomicsAssayData` and `MetabolomicsAssayData` classes to robustly handle assay-specific data, metadata, and processing states.
- **Class Definitions**: These classes enforce strict structural validity, ensuring data integrity throughout the analysis pipeline.

#### Data Import & Vendor Support

- **Native Vendor Support**:
  - **Metabolomics**: MS-Dial output formats.
  - **Lipidomics**: MS-Dial and LipidSearch output formats.
- **Universal Import Engine**: A flexible new import system allows users to map custom annotation fields (e.g. retention time, adduct, formula) to internal standardized columns, enabling support for virtually any vendor output (Beta).
- **Import Validation**: The import module performs rigorous integrity checks, ensuring:
  - Valid unique identifiers (LipidName/MetaboliteName).
  - Consistency between intensity data and sample lists.
  - Automatic cleaning of invalid or empty rows.

#### Quality Control Chain

The dedicated **QC & Filtering** module provides a comprehensive, interactive cleaning pipeline:

1.  **Intensity Filtering**: Interactive filtering based on feature coverage (missing values) within experimental groups or across the entire dataset.
2.  **Duplicate Resolution**: Tools to identify and resolve duplicate feature entries (e.g., isomers or multiple retention times for the same feature) by retaining the most abundant or highest quality peak.
3.  **Internal Standard (ITSD) QC**: Evaluation of internal standard performance, allowing users to select appropriate standards for normalization and visualize their stability across samples.
4.  **Finalization**: Creation of the cleaned, rigorous S4 object ready for normalization.

#### Multi-Omics Integration

- **Automated Export**: The `mod_lipid_summary` and `mod_metab_summary` modules now automatically export the final processed S4 objects to a dedicated `integration/` directory.
- **Integration-Ready**: These exported objects are pre-formatted for seamless loading into downstream multi-omics integration tools (e.g., MOFA2).

### Improvements & Bug Fixes

- **Report Generation**: Fixed a bug in `lipidomics_report.rmd` where the wrong parameter extraction function was called, ensuring all study parameters are now correctly reflected in the generated reports.
- **Documentation**: Comprehensive refactor of `README.md` to reflect the expanded multi-omics capabilities.

---

## Version 0.3.6.3 (Current Release)

### Enrichment Analysis Module Fixes

#### "No Contrasts Available" Bug Fix

- **Fixed strict state checking**: Enrichment module was only accepting `"correlation_filtered"` state, rejecting other valid states like `"normalized"`, `"ruv_corrected"`, `"protein_replicate_filtered"`
- **Added backup observer**: New observer watches `workflow_data$de_analysis_results_list` directly, ensuring contrasts populate as soon as DE analysis completes regardless of tab state
- **Improved state condition**: Now uses `current_state %in% valid_states_for_enrichment` instead of exact string match

#### S4 Object NULL Crash Fix

- **Multiple S4 source fallbacks**: When `state_manager$getState()` returns NULL, now tries:
  1. DE results `theObject` (`de_results_list[[1]]$theObject`)
  2. Combined DE results structure (`de_results_list$theObject`)
- **Safe slot access**: All `@` slot accesses now wrapped with NULL guards and `tryCatch` with sensible fallbacks
- **Prevents**: `"no applicable method for '@' applied to an object of class 'NULL'"` errors

#### Multi-Species Organism Filtering Fix

- **Fixed organism name to taxon ID mapping**: Now handles `Organism` column containing names like `"Mus musculus (Mouse)"` instead of numeric taxon IDs
- **Built-in organism lookup table**: Maps common organism names to NCBI taxon IDs (human, mouse, rat, zebrafish, yeast, etc.)
- **Improved column detection**: Checks multiple column name variations for both organism and accession columns
- **Debug logging**: Logs available columns and mapping results for easier troubleshooting
- **Single-species fallback**: If no organism column found, assumes all proteins are from target organism

### Mixed Species FASTA Workflow Integration

#### Session Export/Restore

- **Export**: `mod_prot_norm.R` now includes `mixed_species_analysis` in exported session data and saves as separate `mixed_species_analysis.RDS` file
- **Restore**: `mod_prot_de.R` restores `mixed_species_analysis` from loaded session, maintaining full workflow continuity
- **Auto-enable filtering**: Enrichment module automatically enables organism filter checkbox when mixed species analysis was enabled at import

#### Workflow Parameter Reporting

- **New report sections**: `createWorkflowArgsFromConfig()` in `func_general_filemgmt.R` now includes:
  - "Mixed Species FASTA Analysis" section with organism distribution
  - "Enrichment Analysis - Organism Filtering" section with protein counts before/after filtering

### DE Analysis Output Improvements

#### Enhanced Long Format Output

- **Clearer column naming**: Renamed `left_group` and `right_group` columns to `numerator` and `denominator` respectively, explicitly indicating the contrast direction.
- **Sample-specific columns**: For single-contrast results, sample columns are now named with the specific Sample ID and Group name (e.g., `log2norm.Sample1.GroupA`) instead of generic indices, improving readability.

### Report Generation Improvements

#### Dynamic DE Summary in Reports

- **Automated Text Generation**: Added logic to read the `num_sig_de_molecules.tab` file and generate a natural language summary paragraph in the "Differential Expression Analysis" section of reports.
- **Summary Details**: Paragraph now dynamically lists the number of upregulated and downregulated proteins for each comparison (e.g., "For the comparison X vs Y, there were 10 upregulated and 5 downregulated proteins.").
- **File Management**: Updated `copyToResultsSummary()` to ensure the `de_proteins_num_sig_de_molecules.tab` file is correctly copied to the `Publication_tables` directory for report access.
- **Affected Reports**: Implemented in `LFQ_report.rmd`, `TMT_report.rmd`, and `DIANN_report.rmd`.
- **Cleanup**: Removed static placeholder text from GO Enrichment sections to prevent misleading interpretations in generated reports.

---

## Version 0.3.6.2

### DE Analysis Output Fixes

#### Windows Path Normalization

- **Fixed volcano plots not saving**: Resolved critical bug where paths with double slashes (`C://`) caused `dir.create()` to silently fail on Windows
- **Added path sanitization**: `outputDeResultsAllContrasts()` now normalizes paths using `gsub("//+", "/")` and `normalizePath()` before directory creation
- **Improved error handling**: Directory creation now verifies success and provides informative error messages

#### NumSigDeMolecules Figure Output

- **Fixed missing NumSigDE barplot**: The `outputDeResultsAllContrasts()` function was missing the code to save the "Number of Significant DE Molecules" figure
- **Complete implementation**: Added logic to aggregate `num_sig_de_molecules_first_go` tables from all contrasts
- **Output files**: Now writes combined table as `.tab` and `.xlsx`, plus faceted barplot as PNG and PDF to `publication_graphs/NumSigDeMolecules/`

#### Mixed FASTA Gene Name Lookup

- **Fixed empty gene names**: Enhanced `getGlimmaVolcanoProteomicsWidget()` to handle mixed-species FASTA databases
- **Base accession matching**: Now strips isoform suffixes (e.g., `P12345-2` → `P12345`) before annotation lookup, improving match rates
- **Improved fallback logic**: Fixed to handle empty strings `""` in addition to `NA` values
- **Smart fallback**: Uses protein accession as display name when no gene name annotation is found

---

## Version 0.3.6.1

### Critical Memory Optimization

#### Root Cause Analysis: Environment Capture

- **Identified hidden memory bloat**: R's internal memory reporting (`pryr::mem_used()`, `gc()`) was showing stable memory while actual process memory (Task Manager) spiked 20GB+
- **Root cause discovered**: ggplot objects and tidyverse pipe operations capture their **entire parent environment**, creating massive hidden memory consumption that R doesn't report
- **S4 slot assignment triggers full object copies**: Modifying any S4 slot can duplicate the entire object in memory

#### New Memory Tracking Utilities (`R/func_general_helpers.R`)

- **`getProcessMemoryMB()`**: Returns ACTUAL process memory from OS (what Task Manager shows)
- **`getRHeapMemoryMB()`**: Returns R's internal heap memory
- **`checkMemoryBoth(step, context)`**: Logs BOTH values + calculates "hidden" memory from environment capture
- **`reportMemoryDelta(baseline, step, context)`**: Shows memory change since baseline with automatic warnings for >500MB or >1GB increases
- **Cross-platform support**: Works on Windows (via `tasklist`) and Unix/Mac (via `ps`)

#### Pearson Correlation Optimization

- **Rewrote `pearsonCorForSamplePairs()`**: Replaced memory-intensive `pivot_longer` + `left_join` approach with efficient matrix algebra using `cor()`
- **Performance improvement**: Correlation calculation now completes in <1 second instead of 20-30 seconds
- **Memory reduction**: From ~23GB intermediate objects to <100MB

#### Plot Memory Management

- **Disk-first approach**: QC plots now save to disk immediately after generation, then clear from memory
- **New `generateCompositeFromFiles()`**: Stitches saved PNG files using `cowplot::draw_image()` instead of holding all plot objects in memory
- **Removed QC_composite_figure S4 storage**: Eliminated massive S4 object that was duplicating all plots

#### Base R Optimization

- **Rewrote `cleanDesignMatrix()`**: Replaced tidyverse pipe chains with base R operations to prevent environment capture
- **Explicit memory cleanup**: Added `rm()` and `gc()` calls after large object operations

#### Instrumented Functions

The following functions now have comprehensive memory tracking showing both R-heap and actual process memory:

- `plotPcaHelper` (R/func_general_plotting.R)
- `removeRowsWithMissingValuesPercent` (R/func_prot_s4_objects.R)
- `filterSamplesByProteinCorrelationThreshold` (R/func_prot_s4_objects.R)
- `cleanDesignMatrix` (R/func_prot_s4_objects.R)
- `pearsonCorForSamplePairs` (R/func_prot_s4_objects.R)

#### Result

- **Eliminated `std::bad_alloc` crashes**: Normalization workflow now completes successfully without memory exhaustion
- **Stable memory profile**: Memory usage stays within reasonable bounds throughout the workflow
- **Session export works**: `saveRDS()` no longer triggers 50GB+ serialization attempts

---

## Version 0.3.6

### Data Import Enhancements

#### Mixed Species FASTA Support (All Workflows)

- Added **mixed species FASTA analysis** for non-specific search databases
- **Available for all proteomics workflows**: DIA-NN, TMT-PD, LFQ-Fragpipe
- **"Multiple organism" checkbox**: Users can enable mixed species analysis by checking the "Mixed species FASTA (analyze organism distribution)" checkbox during import
- **Smart distribution detection**: When the checkbox is enabled, automatically analyzes organism distribution from FASTA headers (OS/OX fields) and protein matches
- **Interactive organism selection**: Modal dialog displays organism distribution table with protein counts and percentages for each detected organism
- **Smart organism detection**: Automatically identifies the most abundant organism based on protein matches
- **Optional data filtering**: Users can choose to filter data to keep only proteins from the selected primary organism
- **UI improvements**: Organism information inputs (Step 3) are automatically disabled when mixed species mode is enabled via the checkbox
- **Processing feedback**: Enhanced processing modal with spinner and status updates during organism distribution analysis
- **Debug output**: Comprehensive terminal logging for troubleshooting import issues

### Design Matrix Builder Improvements

#### New "Remove Samples" Tab

- Added ability to **exclude samples from analysis** directly in the Design Matrix Builder
- Select multiple samples for removal with a single action
- Removed samples are excluded from the design matrix display and all downstream analysis
- **Reversible**: Restore removed samples via Settings tab → Reset Scope → "Removed Samples Only"
- Follows the same reset pattern as other builder operations for consistency

#### Improved Save Design UX

- Added **immediate visual feedback** when clicking "Save Design" button
- Spinning icon with "Saving design matrix and preparing data..." message appears instantly
- Eliminates confusion from perceived UI freeze during file writing and S4 object creation
- Modal transitions smoothly to UniProt annotation progress bar

#### Batch Auto-Assignment

- **Automatic batch detection**: Detects "Batch" column from TMT workflow imports and pre-populates design matrix
- **Cross-batch comparisons enabled**: Batch is kept separate from experimental factors, allowing comparisons across batches (e.g., Treatment vs Control across different batches)
- **Persistent during resets**: Batch column is preserved during design matrix resets since it originates from data import
- Eliminates manual batch assignment for TMT workflows

#### Technical Replicate Group Creation

- **Automatic tech_rep_group identifier**: Creates unique technical replicate group identifiers combining group and replicate numbers
- **Proper imputation grouping**: Enables correct technical replicate grouping for missing value imputation
- **Smart logic**: When technical replicates exist, samples share the same tech_rep_group; when no tech reps exist, each sample has a unique tech_rep_group (prevents inappropriate cross-sample imputation)
- Applied automatically during both design matrix creation and import operations

### RUV Normalization Improvements

#### Pool/QC Sample Handling

- **Smart Pool/QC exclusion**: Pool/QC samples are now **excluded from ANOVA** (negative control selection) and **Pearson correlation** (QC plots) but **INCLUDED in RUV-III correction** (noise estimation)
- **Rationale**: Pool/QC samples should not influence negative control selection or within-group correlation calculations but can help estimate unwanted variation patterns
- **Automatic detection**: Case-insensitive detection of groups containing "Pool" or "QC" in group names
- **Comprehensive logging**: Detailed messages indicating which samples are excluded and why
- **Functions affected**: `getNegCtrlProtAnovaHelper()`, `pearsonCorForSamplePairs()`, `plotPearson()`, `findBestNegCtrlPercentage()`, `ruvCancor()`, `ruvIII_C_Varying()`
- **Validation**: Ensures sufficient non-Pool samples remain for analysis

#### Improved Logging and User Feedback

- **Detailed exclusion logging**: Logs show exactly which samples are excluded and the reason (NA groups, Pool/QC samples, etc.)
- **Sample name reporting**: Lists excluded sample names (up to 5) with count if more samples are excluded
- **Progress information**: Provides counts of samples before and after filtering operations
- **Workflow context**: Log messages include function names and workflow context for easier debugging
- **User-friendly notifications**: Clear notifications in Shiny UI when samples are excluded or operations complete

### Bug Fixes

#### UniProt Annotation

- **Fixed API timeout issue**: Resolved a critical bug where malformed protein IDs (containing full FASTA headers) were being sent to the UniProt API, causing 400 Bad Request errors and timeouts during the annotation step.
- **Robust ID extraction**: Implemented improved parsing logic to correctly extract clean accession IDs from various FASTA header formats (UniProt, generic pipe, space-separated, and colon-prefixed Ensembl IDs) before API queries.

---

## Version 0.3.5

### Major Release: End-to-End GUI Implementation

MultiScholaR v0.3.5 represents a **transformative release** that transitions the package from a collection of R Markdown workflows to a **production-grade, end-to-end graphical user interface** for multi-omics analysis. This release makes advanced proteomics analysis accessible to users without programming expertise while maintaining the transparency and educational value that defines MultiScholaR.

### New Features

#### End-to-End Multiomics GUI

- Complete Shiny application built using the `{golem}` framework
- Production-grade modular architecture following "app-as-a-package" philosophy
- Centralized state management using R6/S4 hybrid architecture
- Workflow-based navigation through all analysis stages
- Interactive data import for multiple proteomics platforms
- Real-time quality control visualizations
- Interactive experimental design builder
- Automated normalization with visual feedback
- Integrated differential expression analysis
- Enrichment analysis with multiple annotation sources

#### Three Complete Proteomics Workflows

- **DIA-NN Workflow**: Full GUI implementation with peptide-to-protein rollup using IQ tool, comprehensive QC pipeline, automated normalization with RUV-IIIc optimization
- **TMT-PD Workflow**: Complete TMT (Tandem Mass Tag) analysis pipeline with protein-level analysis from start, TMT-specific QC procedures
- **LFQ-Fragpipe Workflow**: Label-free quantification workflow with FragPipe-specific data handling and optimization

#### Automated RUV-IIIc Parameter Optimization

- Novel algorithm (`findBestNegCtrlPercentage` and `findBestNegCtrlPercentagePeptides`) eliminates manual parameter tuning
- Systematic parameter testing: Evaluates 1-30% negative control percentages
- Optimal factor selection using canonical correlation analysis
- Composite scoring system balancing separation quality with complexity
- Fully automated and dataset-specific adaptation

#### Publication-Ready Reports

- Automated report generation (HTML and Word formats)
- Workflow-specific templates: `DIANN_report.rmd`, `TMT_report.rmd`, `LFQ_report.rmd`
- Comprehensive analysis documentation with all parameters and results
- Includes QC plots, statistical results, enrichment analyses, and methodology

#### Metabolomics Workflow (R Markdown)

- Fully functional metabolomics analysis workflow
- LC-MS and GC-MS support
- Comprehensive QC pipeline
- Multiple normalization methods including RUVIIIc
- Metabolite pathway enrichment
- Two workflow templates: Starter and experienced versions
- Note: GUI integration planned for v0.4

#### Enhanced R Markdown Workflows

- DIA-NN with limpa imputation: Advanced missing value handling
- Workflow variants: Starter (educational) and experienced (streamlined) versions
- Improved documentation and educational content

### Architecture Improvements

- Modular Shiny framework with self-contained modules for each workflow stage
- State management system using WorkflowState R6 class
- Enhanced project structure with `inst/app/`, `inst/workbooks/`, `inst/reports/`, and `dev/` directories
- Function-based organization with reusable core functions
- Easy extension capability for new omics types

### User Experience Enhancements

- MultiScholaR Launcher: Platform-specific launchers (Windows/macOS) with automatic setup
- Comprehensive README update with GUI instructions
- Two usage options: GUI (recommended) and R Markdown (advanced)
- Clear workflow diagrams using Mermaid
- Detailed architecture documentation

### Technical Improvements

- Improved code organization with modular architecture
- Enhanced quality control with interactive visualizations
- Advanced normalization with automated optimization
- Better error handling in workflow state management
- Enhanced data validation during import
- Improved visualization quality and performance
- Enhanced logging and debugging capabilities

### Breaking Changes

- Banner image location moved from `images/MultiScholaR.png` to `inst/shiny/www/MultiScholaR.png`
- Some workflow files renamed for consistency (e.g., `DIA_workflow_beginner.rmd` → `DIA_workflow_starter.rmd`)
- New package structure with `inst/app/` and `inst/reports/` directories

### Dependencies Added

- `{golem}`: Shiny application framework
- `DT`: Interactive data tables
- `shinyjqui`: Enhanced UI components
- Additional Shiny ecosystem packages

### Documentation

- Comprehensive README rewrite with GUI focus
- Architecture documentation with detailed explanation of modular design
- Workflow diagrams showing visual representation of analysis pipeline
- Usage instructions for both GUI and R Markdown users

---

## Version 0.2

### Initial Multiomics Functionality

- Core multiomics workflow implementation
- Cross-omics data linking
- Factor analysis methods (MOFA) with visualization
- Pathway/StringDB integration
- Multiomic pathway visualisations
- Basic R Markdown workflows for proteomics
