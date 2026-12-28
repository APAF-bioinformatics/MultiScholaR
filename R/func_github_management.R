# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

#' Push Standard Project Files to GitHub (Wrapper for New Directory Structure)
#'
#' Sends the omic's source folder as it is, including copies of input files and saved session data.
#'
#' @details Calls [pushProjectToGithub()] with the omic's base and source folders; see there for the checks
#'   made before anything is created on GitHub, what is sent, and where.
#'
#' @param project_dirs The project_dirs object returned by setupDirectories()
#' @param omic_type The omic type (e.g., "proteomics", "metabolomics")
#' @param experiment_label The experiment label
#' @param project_id Project identifier for the new repository and workflow file
#' @param github_org Your GitHub organization or username
#' @param github_user_email Email associated with GitHub account
#' @param github_user_name GitHub username for commits
#' @param commit_message Commit message (default: "Initial project commit")
#' @param private Boolean indicating if repository should be private (default: TRUE)
#'
#' @return Invisible TRUE if successful
#' @export
pushProjectToGithubFromDirs <- function(project_dirs,
                                       omic_type,
                                       experiment_label,
                                       project_id,
                                       github_org = getOption("github_org", "your_organization_here"),
                                       github_user_email = getOption("github_user_email", "your_email@example.com"),
                                       github_user_name = getOption("github_user_name", "your_github_username"),
                                       commit_message = "Initial project commit",
                                       private = TRUE) {
  
  # Extract the directory key for this omic type and experiment
  dir_key <- paste0(omic_type, "_", experiment_label)
  
  # Check if the key exists in project_dirs
  if (!dir_key %in% names(project_dirs)) {
    # Try without the experiment label (for cases where label is NULL)
    dir_key <- omic_type
    if (!dir_key %in% names(project_dirs)) {
      stop("Cannot find directory structure for omic_type '", omic_type, 
           "' and experiment_label '", experiment_label, "' in project_dirs. ",
           "Available keys: ", paste(names(project_dirs), collapse = ", "))
    }
  }
  
  # Extract the paths from the project_dirs structure
  current_paths <- project_dirs[[dir_key]]
  
  if (is.null(current_paths$base_dir) || is.null(current_paths$source_dir)) {
    stop("Missing required paths (base_dir or source_dir) in project_dirs structure for key: ", dir_key)
  }
  
  # Call the original pushProjectToGithub function with extracted paths
  pushProjectToGithub(
    base_dir = current_paths$base_dir,
    source_dir = current_paths$source_dir,
    project_id = project_id,
    github_org = github_org,
    github_user_email = github_user_email,
    github_user_name = github_user_name,
    commit_message = commit_message,
    private = private
  )
}

#' Push Standard Project Files to GitHub
#'
#' Sends the omic's source folder as it is, including copies of input files and saved session data.
#'
#' @details Before anything is created on GitHub the function checks the Project ID (letters, digits, '.', '-' and
#'   '_' only; not ending in '.'; not a Windows device name such as NUL), finds the project's one R Markdown file, and checks the project's `<project id>.Rproj` file, the
#'   git program (2.31 or later) and that no file is larger than GitHub's limit of 100 MB for one file. It then
#'   creates a repository named after the Project ID in the GitHub organisation `github_org`, always private
#'   (the `private` argument is ignored): visible to the organisation's owners and to the members its settings
#'   allow. It pushes one commit to its `main` branch holding the R Markdown file (as
#'   `scripts/proteomics/<project id>.Rmd`), the `.Rproj` file and every file of `source_dir` except
#'   names ending in `DIA_workflow.Rmd` or `data_cln.tab` (at any depth) and the folders the application sets earlier
#'   files aside in (`design-kept-*`, `design-write-*`, `earlier_design_*`, `replaced_by_session_load*`, `set_aside_before_copy_*`). In the
#'   application `source_dir` is
#'   `scripts/<omic>/`, which holds the design and contrast tables, `study_parameters.txt`,
#'   `analysis_record.json` and any exported session state; for lipidomics, metabolomics and transcriptomics
#'   `import_sources/` (exact copies of the input files) and the imported tables; for proteomics the session
#'   archive (`filtered_session_*.msdia.tar`), its `.RDS` files, `peptide-checkpoints/` and
#'   `reference_mapping/inputs/`. The token from `gh::gh_token()` is never written to a file: git receives
#'   it only for the push. The temporary copy is removed whatever the outcome. A failure GitHub reports after the
#'   creation leaves the new repository empty, and the message names it.
#'
#' @param base_dir Base directory of the project
#' @param source_dir Source directory containing workflow files (scripts/proteomics)
#' @param project_id Project identifier for the new repository and workflow file
#' @param github_org Your GitHub organization or username
#' @param github_user_email Email associated with GitHub account
#' @param github_user_name GitHub username for commits
#' @param commit_message Commit message (default: "Initial project commit")
#' @param private Boolean indicating if repository should be private (default: TRUE)
#'
#' @return Invisible TRUE if successful
#' @importFrom utils menu
#' @importFrom fs path_rel dir_ls dir_tree
#' @export
pushProjectToGithub <- function(base_dir,
                               source_dir,
                               project_id,
                               github_org = getOption("github_org", "your_organization_here"),
                               github_user_email = getOption("github_user_email", "your_email@example.com"),
                               github_user_name = getOption("github_user_name", "your_github_username"),
                               commit_message = "Initial project commit",
                               private = TRUE) {
  requireOptionalPackage("git2r", "pushing a project to GitHub")
  
  # === DEBUG: Print base_dir ===
  # message("DEBUG: Entered pushProjectToGithub. base_dir: ", base_dir)
  
  # Use gh package's token function
  github_token <- gh::gh_token()
  
  # === DEBUG: Check token ===
  if (is.null(github_token) || nchar(github_token) == 0) {
      stop("DEBUG: Failed to retrieve GitHub token from gh::gh_token()")
  } else {
      # message("DEBUG: Retrieved GitHub token (starts with: ", substr(github_token, 1, 6), "...)")
  }
  
  # Validate inputs
  if (missing(project_id)) {
    stop("project_id is required")
  }
  
  if (github_org == "your_organization_here") {
    stop("Please specify your GitHub organization or username using options() or as a parameter")
  }
  
  # KIT-245 Part S item 0: the Project ID names a folder under tempdir() that is deleted recursively, and the
  # repository; it is checked before any path is built (legacy: an ID that climbed out of tempdir() named a folder
  # there that was deleted). Letters are listed (R's ?regex: ranges are locale-dependent); a final '.' (which also
  # covers '.', '..' and '...', and which Windows drops) and Windows device names are refused (audit I03).
  if (!is.character(project_id) || length(project_id) != 1L || is.na(project_id) ||
      !grepl("^[ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789._-]{1,100}$", project_id) ||
      grepl("\\.$", project_id) ||
      grepl("^(con|prn|aux|nul|com[1-9]|lpt[1-9])(\\..*)?$", project_id, ignore.case = TRUE)) {
    cli::cli_abort(
      "the Project ID may contain only letters, digits, '.', '-' and '_', may not end in '.' and may not be a Windows device name such as NUL or COM1 (it becomes the repository's name on GitHub); nothing was created.",
      class = "multischolar_github_project_id_invalid"
    )
  }

  # Create new repository name
  repo_name <- project_id
  
  # Create temporary directory for files
  temp_dir <- file.path(tempdir(), repo_name)
  
  # Clean up existing temp directory if it exists
  if (dir.exists(temp_dir)) {
    unlink(path.expand(as.character(temp_dir)), recursive = TRUE, force = TRUE, expand = FALSE)
  }
  dir.create(temp_dir, recursive = TRUE)
  # KIT-245 Part S item 1: the staged copy of the user's files is removed on every exit, error or not.
  on.exit(unlink(temp_dir, recursive = TRUE, force = TRUE, expand = FALSE), add = TRUE)

  # === DEBUG: Print temp_dir ===
  # message("DEBUG: Created temp_dir: ", temp_dir)
  
  # Recursively find all R Markdown files in base_dir (case-insensitive) using fs
  # This tends to be more robust with paths and regex across platforms
  # STEP 1: List ALL files recursively
  all_files_found <- fs::dir_ls(
      path = base_dir
      # , regexp = "\\.[Rr][Mm][Dd]$" # Remove regex for now
      , recurse = TRUE
      , type = "file"
      , fail = FALSE # Don't error if path doesn't exist, just return empty
  )
  
  # === DEBUG: Print ALL files found by fs::dir_ls before ANY filtering ===
  # message("DEBUG: ALL files found by fs::dir_ls (no pattern):")
  # print(all_files_found)
  
  # STEP 2: Filter for Rmd files using grepl (case-insensitive)
  all_rmd_files <- all_files_found[grepl("\\.[Rr][Mm][Dd]$", all_files_found)]
  
  # === DEBUG: Print files after grepl filtering ===
  # message("DEBUG: Files after grepl filtering for Rmd:")
  print(all_rmd_files)
  
  # === DEBUG: Print files found by fs::dir_ls BEFORE filtering ===
  # message("DEBUG: Files found by fs::dir_ls before filtering:") # Original debug line
  # print(all_rmd_files) # Original debug line
  
  workflow_file <- NULL # Initialize variable
  
  if (length(all_rmd_files) == 0) {
    stop("No R Markdown files (.Rmd, .rmd, .RMD) found recursively in: ", base_dir)
  } else if (length(all_rmd_files) == 1) {
    workflow_file <- all_rmd_files[1]
    message("Using the only R Markdown file found: ", fs::path_rel(workflow_file, start = base_dir))
  } else {
    message("Multiple R Markdown files found. Please select one to use as the main project workflow:")
    # Display relative paths for clarity in the menu
    relative_paths <- fs::path_rel(all_rmd_files, start = base_dir)
    selection <- utils::menu(
        choices = relative_paths
        , title = "Select the main workflow file:"
    )
    if (selection == 0) {
        stop("User cancelled file selection.")
    }
    workflow_file <- all_rmd_files[selection]
    message("Selected workflow file: ", fs::path_rel(workflow_file, start = base_dir))
  }
  
  # Convert selected workflow file to character for downstream use
  workflow_file_char <- as.character(workflow_file)
  
  # Define the new workflow filename with project_id
  new_workflow_name <- paste0(project_id, ".Rmd") # Use consistent .Rmd extension
  
  # Create directory structure in temp folder
  scripts_proteomics_dir <- file.path(temp_dir, "scripts", "proteomics")
  dir.create(scripts_proteomics_dir, recursive = TRUE)
  
  # === Create .gitignore file ===
  gitignore_path <- file.path(temp_dir, ".gitignore")
  gitignore_content <- c(
    "# Ignore large data files",
    "data_cln.tab",
    "",
    "# R temporary files and caches",
    ".Rproj.user/",
    ".Rhistory",
    ".Rdata",
    ".Ruserdata",
    "*.RData",
    ".httr-oauth",
    "*\\.Rproj.user",
    "*\\.Rhistory",
    "*\\.Rdata",
    "*\\.Ruserdata",
    "*\\*.RData",
    "*\\.httr-oauth"
  )
  writeLines(gitignore_content, gitignore_path)
  # message("DEBUG: Created .gitignore file at: ", gitignore_path)
  
  # Copy and rename workflow file to scripts/proteomics with new name
  file.copy(
    from = workflow_file,
    to = file.path(scripts_proteomics_dir, new_workflow_name),
    overwrite = TRUE
  )
  
  # Copy Rproj file
  rproj_file <- file.path(base_dir, paste0(project_id, ".Rproj"))
  if (!file.exists(rproj_file)) {
    stop("R project file does not exist: ", rproj_file)
  }
  file.copy(
    from = rproj_file,
    to = file.path(temp_dir, basename(rproj_file)),
    overwrite = TRUE
  )
  
  # KIT-245 Part S item 2: the git program, checked before the user's files are staged and before GitHub is called.
  if (!nzchar(Sys.which("git"))) {
    cli::cli_abort(
      "pushing needs the git program, which was not found on this computer, so nothing was created on GitHub. Install Git (git-scm.com), start R again and press Push again.",
      class = "multischolar_github_git_missing"
    )
  }
  # KIT-245 Part S item 1b: git 2.31 or later (kept by the coordinator's ruling on audit I01, although the
  # command-line credential options below do not need it). An unreadable version is refused like an old one.
  git_version_text <- tryCatch(
    system2("git", "--version", stdout = TRUE, stderr = FALSE),
    error = function(e) paste("an unreadable version:", conditionMessage(e))
  )
  git_version_text <- paste(git_version_text, collapse = " ")
  git_version <- regmatches(git_version_text, regexpr("[0-9]+\\.[0-9]+(\\.[0-9]+)?", git_version_text))
  if (length(git_version) != 1L || numeric_version(git_version) < numeric_version("2.31")) {
    git_found <- if (length(git_version) == 1L) git_version else git_version_text
    cli::cli_abort(
      "pushing needs git 2.31 or later; this computer has {git_found}, so nothing was created on GitHub. Update Git (git-scm.com), start R again and press Push again.",
      class = "multischolar_github_git_too_old"
    )
  }

  # Copy other files from source_dir (excluding any DIA workflow files)
  source_files <- list.files(source_dir, full.names = TRUE)
  # Ensure we don't accidentally copy the selected workflow file again if it happens to be in source_dir
  # Also keep the original exclusion logic for generic DIA_workflow files
  # *** AND explicitly exclude data_cln.tab ***
  normalized_workflow_file <- normalizePath(workflow_file_char, winslash = "/")
  excluded_files <- c("DIA_workflow\\.R[mM][dD]$", "data_cln\\.tab$", "^cfg\\.tmp$") # cfg.tmp: a left-over of an interrupted config.ini write
  source_files_to_copy <- source_files[
    !grepl(paste(excluded_files, collapse="|"), basename(source_files)) & # Check basename against patterns
    normalizePath(source_files, winslash = "/") != normalized_workflow_file
  ]

  if (length(source_files_to_copy) > 0) {
    file.copy(
      from = source_files_to_copy,
      to = scripts_proteomics_dir,
      recursive = TRUE,
      overwrite = TRUE
    )
  }
  # Set-aside copies hold earlier data tables: neither those folders nor a data table in any subfolder is sent.
  unlinkStagedSetAside(scripts_proteomics_dir, source_dir)
  
  # KIT-245 Part S item 3: GitHub refuses a file over 100 MiB; checked before the repository is created. The file is
  # named by its path in the project's source folder, not the staged one (scripts/proteomics for every omic).
  staged_files <- list.files(temp_dir, recursive = TRUE, all.files = TRUE, full.names = TRUE)
  too_large <- staged_files[file.size(staged_files) > 100 * 1024^2]
  if (length(too_large) > 0L) {
    staged_rel <- as.character(fs::path_rel(too_large, start = temp_dir))
    staged_prefix <- "scripts/proteomics/"
    from_source <- startsWith(staged_rel, staged_prefix)
    too_large_shown <- staged_rel
    too_large_shown[from_source] <- as.character(fs::path_rel(
      file.path(source_dir, substring(staged_rel[from_source], nchar(staged_prefix) + 1L)),
      start = base_dir
    ))
    source_shown <- as.character(fs::path_rel(source_dir, start = base_dir))
    cli::cli_abort(
      "{too_large_shown} {?is/are} larger than GitHub's limit of 100 MB for one file, so nothing was created on GitHub. Remove {?it/them} from {source_shown} or keep the project in Git another way.",
      class = "multischolar_github_file_too_large"
    )
  }

  # Initialize git repository
  repo <- git2r::init(temp_dir)
  
  # === DEBUG: List files in temp_dir BEFORE git add ===
  # message("DEBUG: Contents of temp_dir before git add:")
  # print(fs::dir_tree(temp_dir))
  
  # Configure git user
  git2r::config(repo, user.name = github_user_name, user.email = github_user_email)
  
  # Stage all files
  git2r::add(repo, "*")
  
  # === DEBUG: Check git status AFTER git add ===
  # message("DEBUG: Git status after git add:")
  # print(git2r::status(repo))
  
  # Create initial commit
  git2r::commit(repo, message = commit_message)
  
  # === DEBUG: Show commit details ===
  # This requires the commit object, let's get the last commit
  last_commit <- git2r::last_commit(repo)
  # Get the current branch AFTER the commit
  current_branch_obj <- git2r::repository_head(repo)
  # Check if it's a valid branch head (not detached)
  if (!git2r::is_branch(current_branch_obj)) {
      stop("Repository is in a detached HEAD state after commit.")
  }
  current_branch_name <- current_branch_obj$name
  # message("DEBUG: Branch name after commit: ", current_branch_name)
  
  # Rename branch to 'main' if it's not already 'main'
  target_branch_name <- "main"
  if (current_branch_name != target_branch_name) {
    # message("DEBUG: Renaming local branch from '", current_branch_name, "' to '", target_branch_name, "'")
    # Find the branch object and rename it
    branch_to_rename <- git2r::branches(repo, "local")[[current_branch_name]]
    if (is.null(branch_to_rename)) {
        stop("Could not find local branch object: ", current_branch_name)
    }
    git2r::branch_rename(branch_to_rename, target_branch_name)
    # message("DEBUG: Branch renamed successfully.")
    # Update current branch name variable for push
    current_branch_name <- target_branch_name 
  }
  
  # message("DEBUG: Last commit details:")
  # print(last_commit)
  
  # Create repository in the organization
  tryCatch({
    gh::gh(
      "POST /orgs/{org}/repos",
      org = github_org,
      .token = github_token,
      name = repo_name,
      private = TRUE,
      auto_init = FALSE,
      description = sprintf("Project repository for %s", project_id)
    )
  }, error = function(e) {
    stop(sprintf("Failed to create repository: %s", e$message))
  })
  
  # KIT-245 Part S item 1b: the remote URL holds no token, so no file holds it.
  remote_url <- sprintf("https://github.com/%s/%s.git", github_org, repo_name)

  # Push to GitHub using the potentially renamed 'main' branch via system() call
  tryCatch({
    # KIT-245 Part S item 4: an error adding the remote, after the creation, gets the message naming the repository.
    git2r::remote_add(repo, "origin", remote_url)

    # Construct the git command to run in the temp directory
    # KIT-245 Part S item 1b (audit I01): the credential helper is given on git's command line, after an empty
    # helper that clears the user's own; it answers only `get` for https://github.com (audit N01) and reads the token
    # from MSR_GITHUB_PUSH_TOKEN, whose name alone is on the command line (single-quoted on Unix, where system() uses
    # /bin/sh, so the shell cannot expand it).
    git_cmd <- sprintf("git -c credential.helper= -c %s -C %s push origin %s",
                       shQuote(githubPushCredentialHelper()),
                       shQuote(normalizePath(temp_dir, winslash = "/", mustWork = FALSE)), # Normalize and quote path
                       paste0("refs/heads/", current_branch_name))
                       
    # message("DEBUG: Attempting push via system() command: git push origin ", paste0("refs/heads/", current_branch_name), " (in dir: ", normalizePath(temp_dir, winslash = "/", mustWork = FALSE), ")")
    
    # Execute the command. KIT-245 Part S item 1b: the token is in the environment for this call alone (a non-empty
    # value, which Windows keeps) and restored when it returns.
    push_output <- withr::with_envvar(
      c(MSR_GITHUB_PUSH_TOKEN = as.character(unclass(github_token))),
      system(git_cmd, intern = TRUE, ignore.stderr = FALSE)
    )
    
    # Check the system command exit status (0 means success)
    exit_status <- attr(push_output, "status")
    # message("DEBUG: system('git push') exit status: ", exit_status)
    # message("DEBUG: system('git push') output:")
    # print(push_output)
    
    if (!is.null(exit_status) && exit_status != 0) {
        stop("system('git push') failed with exit code: ", exit_status)
    }
    
    # === DEBUG: Push successful ===
    # message("DEBUG: system('git push') command appeared successful (exit code 0).")
  }, error = function(e) {
    # === DEBUG: Push FAILED ===
    print(e)
    # KIT-245 Part S item 4: the repository now exists, empty; the message names it.
    push_reason <- conditionMessage(e)
    cli::cli_abort(
      "the repository {github_org}/{repo_name} was created on GitHub but the files could not be sent ({push_reason}). It is empty: delete it on GitHub or use another Project ID.",
      class = "multischolar_github_push_failed"
    )
  })
  
  # Clean up
  # === DEBUG: Temporarily disabled cleanup to allow inspection ===
  # message("DEBUG: Skipping cleanup of temp_dir: ", temp_dir)
  unlink(path.expand(as.character(temp_dir)), recursive = TRUE, expand = FALSE)
  
  # Create success message with clickable URL
  repo_url <- sprintf("https://github.com/%s/%s", github_org, repo_name)
  message("Successfully pushed files to ", repo_url)
  message("Repository created at: ", repo_url)
  message("Workflow file renamed to: ", new_workflow_name)
  
  invisible(TRUE)
}

#' Take out of the staged copy the folders the application sets earlier files aside in, and every `data_cln.tab`, at any
#' depth. A file that merely has such a folder's name stays. One that cannot be removed stops the push.
#' @param staged The staged copy of the source folder.
#' @param sourceDir The source folder, named in the refusal.
#' @noRd
unlinkStagedSetAside <- function(staged, sourceDir) {
  entries <- list.files(staged, recursive = TRUE, all.files = TRUE, include.dirs = TRUE, no.. = TRUE, full.names = TRUE)
  aside <- grepl("^(design-kept-|design-write-|earlier_design_|replaced_by_session_load|set_aside_before_copy_)", basename(entries)) &
    dir.exists(entries)
  data <- grepl("data_cln[.]tab$", basename(entries)) & !dir.exists(entries)
  leave <- entries[aside | data]
  unlink(leave, recursive = TRUE, force = TRUE, expand = FALSE)
  left <- leave[file.exists(leave)]
  if (length(left)) {
    names_left <- as.character(fs::path_rel(left, start = staged))
    cli::cli_abort(
      "{names_left} must not be sent to GitHub and could not be left out, so nothing was created on GitHub. Move {?it/them} out of {sourceDir}, then push again.",
      class = "multischolar_github_set_aside_left"
    )
  }
  invisible(NULL)
}

#' The credential helper of a push (KIT-245 Part S item 1b; AUDIT-KIT-245-impl-20261125 I01, N01): a `credential.helper`
#' setting for git's `-c` that answers only `get` for `https://github.com`, with the token read from
#' `MSR_GITHUB_PUSH_TOKEN` (never written into the setting).
#' @noRd
githubPushCredentialHelper <- function() {
  paste0(
    "credential.helper=!f() { test \"$1\" = get || return 0; p=; h=; ",
    "while IFS= read -r l && test -n \"$l\"; do case \"$l\" in protocol=*) p=${l#protocol=};; host=*) h=${l#host=};; esac; done; ",
    "if test \"$p\" = https && test \"$h\" = github.com; then ",
    "echo username=x-access-token; echo \"password=$MSR_GITHUB_PUSH_TOKEN\"; fi; }; f"
  )
}
