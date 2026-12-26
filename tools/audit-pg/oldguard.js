(function() {
  if (window.msrPressGuard) return;
  var step = /(^|-)((apply|revert)(_[a-z0-9_]+)?|resolve_duplicates|remove_samples|finalize_qc|run_normalization|reset_normalization|skip_correlation_filter|export_session(_state)?|export_filtered_session|save_results|confirm_design_resave|confirm_design_file|confirm_import|confirm_load_session|confirm_reset|confirm_organism|psm_confirm|process_import|process_data|import_again|finalize_without_filter|run_without_standards|(rollup|protein_peptide)_without_qvalue|sample_roles_(use|keep)|tmt_(keep|drop)_channels|tmt_repeats_(different|same)|run_da_analysis|run_enrichment_analysis|run_ruviii_export|save_heatmap|save_workflow_args|copy_to_publication|generate_report|push_to_github|refmap_run|save_peptide_checkpoint|open_peptide_checkpoint|load_filtered_session|[a-z0-9_]+_confirm)$/;
  var held = [];
  var release = function(entry) {
    clearInterval(entry.timer);
    entry.button.classList.remove('msr-pressed');
    held.splice(held.indexOf(entry), 1);
  };
  var releaseAll = function() { held.slice().forEach(release); };
  var steps = function() { var d = window.msrDesktop; return d && d.running ? Object.keys(d.running) : []; };
  var working = function(e) { return steps().some(function(id) { return e.before.indexOf(id) < 0; }); };
  window.msrPressGuard = { releaseAll: releaseAll };
  document.addEventListener('click', function(event) {
    var button = event.target && event.target.closest && event.target.closest('.action-button');
    if (!button) return;
    var test = button.getAttribute('data-testid') || '';
    if (!step.test(button.id) && test.indexOf('integration-') !== 0) return;
    if (button.classList.contains('msr-pressed')) {
      event.preventDefault();
      event.stopImmediatePropagation();
      return;
    }
    button.classList.add('msr-pressed');
    var idle = !document.documentElement.classList.contains('shiny-busy') && held.every(function(e) { return e.done; });
    var entry = { button: button, fromIdle: idle, at: Date.now(), before: steps() }, quiet = 0;
    entry.timer = setInterval(function() {
      if (document.documentElement.classList.contains('shiny-busy')) { entry.worked = true; quiet = 0; return; }
      quiet += 100;
      if (working(entry)) return;
      if ((entry.worked && quiet >= 400) || quiet >= 1500) release(entry);
    }, 100);
    held.push(entry);
  }, true);
  var connection = function() {
    if (!window.jQuery) return;
    window.jQuery(document).on('shiny:disconnected shiny:connected', releaseAll);
    window.jQuery(document).on('shiny:busy', function() { held.forEach(function(e) { e.worked = true; }); });
    window.jQuery(document).on('shiny:idle', function() {
      held.forEach(function(e) {
        if (!e.fromIdle || !e.worked || e.done || working(e)) return;
        e.done = true;
        clearInterval(e.timer);
        e.timer = setTimeout(function() { release(e); }, Math.max(0, e.at + 500 - Date.now()));
      });
    });
  };
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', connection); else connection();
})();
