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

# Theme and page script for contrast, keyboard use and names (UX audit group 5, G4-02, G4-07). Both are in the page
# head after the older theme rules, so these rules win. Contrast figures are against WCAG 2: 4.5 to 1 for text,
# 3 to 1 for edges and focus outlines.

#' The style rules.
#' @noRd
appAccessibilityCss <- function() {
  "
  /* G5-01: lists and plain tables inherit a light colour in the dark theme; light boxes keep a dark one. */
  body.dark-mode .content-wrapper { color: #e4e4e4; }
  body.dark-mode div[style*='background-color: white'],
  body.dark-mode div[style*='background-color: #e8f4fd'],
  body.dark-mode div[style*='background-color: #f0fff4'],
  body.dark-mode div[style*='background-color: #fef5e7'] { color: #212529; }
  body.dark-mode .table-striped:not([style*='background-color']) > tbody > tr:nth-of-type(odd),
  body.dark-mode .table-hover:not([style*='background-color']) > tbody > tr:hover { background-color: #1f2f55; }
  body.dark-mode div[style='color: #212529;'] table.table { color: #e4e4e4; }
  body.dark-mode table.dataTable tbody tr[style*='background-color: rgb(255, 243, 205)'],
  body.dark-mode table.dataTable tbody tr[style*='background-color: rgb(255, 243, 205)'] > td {
    background-color: #fff3cd !important;
    color: #1a1a1a !important;
  }

  /* G5-16: small texts with a fixed grey or blue of their own. */
  body.dark-mode .content-wrapper [style*='color: #666'], body.dark-mode .content-wrapper [style*='color: blue'] {
    color: #c8cfd8 !important;
  }
  body.dark-mode .content-wrapper [style*='color: blue'] { font-weight: 700; }

  /* G5-04: white text on darker button and message colours; tabs that are not open. */
  .btn.btn-primary, .btn.btn-success, .btn.btn-danger, .btn.btn-warning, .btn.btn-info { color: #fff !important; }
  .btn.btn-primary { background-color: #1f6fa8; border-color: #1f6fa8; }
  .btn.btn-success { background-color: #1e7b45; border-color: #1e7b45; }
  .btn.btn-danger { background-color: #b33a2b; border-color: #b33a2b; }
  .btn.btn-warning { background-color: #8a5a00; border-color: #8a5a00; }
  .btn.btn-info { background-color: #17657d; border-color: #17657d; }
  .btn.btn-primary:hover, .btn.btn-success:hover, .btn.btn-danger:hover, .btn.btn-warning:hover,
  .btn.btn-info:hover { filter: brightness(1.12); }
  .alert-info, .callout.callout-info { background-color: #17657d !important; border-color: #17657d !important; color: #fff !important; }
  .alert-success, .callout.callout-success { background-color: #1e7b45 !important; border-color: #1e7b45 !important; color: #fff !important; }
  .alert-warning, .callout.callout-warning { background-color: #8a5a00 !important; border-color: #8a5a00 !important; color: #fff !important; }
  .alert-danger, .callout.callout-danger { background-color: #b33a2b !important; border-color: #b33a2b !important; color: #fff !important; }
  :is(.alert-info, .alert-success, .alert-warning, .alert-danger) :is(p, h4, h5, label, .help-block, a, .text-muted),
  .callout:is(.callout-info, .callout-success, .callout-warning, .callout-danger) p {
    color: #fff !important;
  }
  body.dark-mode .nav > li:not(.active) > a { color: #e4e4e4 !important; }
  body.dark-mode .nav > li:not(.active) > a:hover, body.dark-mode .nav > li:not(.active) > a:focus { background-color: #1a4a6e; }
  body.dark-mode .shiny-notification p, body.dark-mode .shiny-notification h4, body.dark-mode .shiny-notification h5,
  body.dark-mode .shiny-notification label { color: inherit !important; }

  /* G5-16: the small marks beside a setting, the steps not reached yet, a table's Copy, CSV and Excel buttons and its
     page numbers. */
  body.dark-mode .text-muted { color: #a9b4c4; }
  body.dark-mode div[style*='background-color: white'] .text-muted { color: #5c5c5c; }
  body.dark-mode .stepper-step.step-pending .stepper-label { color: #9aa8ba; }
  /* The ground of a table's buttons and page numbers is see-through, so their text is light in the dark theme. */
  body.dark-mode div.dt-buttons button.dt-button, body.dark-mode div.dt-buttons button.dt-button:hover,
  body.dark-mode div.dt-buttons button.dt-button:focus, body.dark-mode .dataTables_wrapper a.paginate_button,
  body.dark-mode .dataTables_wrapper a.paginate_button:hover, body.dark-mode .dataTables_wrapper a.paginate_button:focus,
  body.dark-mode .dataTables_wrapper a.paginate_button.current { color: #e4e4e4 !important; }
  body.dark-mode .dataTables_wrapper a.paginate_button.disabled,
  body.dark-mode .dataTables_wrapper a.paginate_button.disabled:hover { color: #a9b4c4 !important; }

  /* G5-05: text typed into a drop-down, and its arrow. */
  body.dark-mode .selectize-input input { color: #e4e4e4 !important; }
  body.dark-mode .selectize-control.single .selectize-input::after { border-top-color: #e4e4e4 !important; }

  /* G5-06: a visible focus. */
  a:focus-visible, button:focus-visible, .btn:focus-visible, .form-control:focus-visible, .btn-file:focus-within,
  .selectize-input.focus, input:focus-visible, select:focus-visible, textarea:focus-visible, summary:focus-visible,
  [tabindex]:focus-visible { outline: 2px solid #1f6fa8 !important; outline-offset: 2px; }
  /* the page heading is given the focus so that it is read out; it is not a control, so it has no frame */
  h2[tabindex='-1']:focus, h2[tabindex='-1']:focus-visible { outline: none !important; }
  body.dark-mode a:focus-visible, body.dark-mode button:focus-visible, body.dark-mode .btn:focus-visible,
  body.dark-mode .form-control:focus-visible, body.dark-mode .btn-file:focus-within,
  body.dark-mode .selectize-input.focus, body.dark-mode input:focus-visible, body.dark-mode select:focus-visible,
  body.dark-mode textarea:focus-visible, body.dark-mode summary:focus-visible,
  body.dark-mode [tabindex]:focus-visible { outline-color: #7fc4ff !important; }
  .main-sidebar a:focus-visible, .main-header a:focus-visible { outline-color: #fff !important; outline-offset: -2px; }

  /* G5-04: the value shown above a slider. */
  body .irs--shiny .irs-single, body .irs--shiny .irs-from, body .irs--shiny .irs-to { background-color: #1f6fa8; }
  body .irs--shiny .irs-single:before, body .irs--shiny .irs-from:before, body .irs--shiny .irs-to:before {
    border-top-color: #1f6fa8;
  }

  /* G5-07: edges of boxes, tiles and input boxes. */
  body.dark-mode .box, body.dark-mode .well, body.dark-mode .nav-tabs-custom, body.dark-mode .omic-selection-box,
  body.dark-mode .form-control, body.dark-mode .selectize-input { border: 1px solid #6b7fa3 !important; }
  body.dark-mode .box { border-top-width: 3px !important; }

  /* G4-05: a chosen tile says so. */
  .omic-selection-box { position: relative; }
  .omic-selection-box.selected, body.dark-mode .omic-selection-box.selected { border: 3px solid #1f6f9f !important; }
  body.dark-mode .omic-selection-box.selected { border-color: #2b8ac4 !important; }
  .omic-selection-box.selected::after {
    content: '\\2713  Selected'; position: absolute; top: 8px; right: 12px; font-weight: 700;
  }
  .integration-auto-note { display: none; }
  .omic-selection-box.selected.auto .integration-auto-note { display: block; }
  body.msr-project-open .msr-before-project { display: none; }

  /* G5-10: the open entry of the left menu. */
  #dynamic_menu > li.active > a, .sidebar-menu > li.active > a { box-shadow: inset 3px 0 0 #7fc4ff; }
  #dynamic_menu > li.active > a { background-color: #1e282c; color: #fff; }
  body.dark-mode #dynamic_menu > li > a { color: #e4e4e4 !important; }
  body.dark-mode #dynamic_menu > li.active > a, body.dark-mode #dynamic_menu > li:hover > a {
    background-color: #1a1a2e !important; color: #fff !important;
  }

  /* G5-19: the light theme, the close mark of a message, the pulsing step. */
  body:not(.dark-mode) .main-header .logo, body:not(.dark-mode) .main-header .logo:hover { background-color: #1f6fa8; }
  body:not(.dark-mode) .help-block, body:not(.dark-mode) .text-muted { color: #5c5c5c; }
  body:not(.dark-mode) .content-wrapper a:not(.btn), body:not(.dark-mode) .content-wrapper .ruv-design summary { color: #23527c; }
  body:not(.dark-mode) .nav-pills > li.active > a { color: #fff; background-color: #1f6fa8; }
  body:not(.dark-mode) .stepper-step.step-completed .stepper-label { color: #1e7b45; }
  body:not(.dark-mode) .stepper-step.step-current .stepper-label { color: #1f6fa8; }
  body:not(.dark-mode) .stepper-step.step-pending .stepper-label { color: #5f6b76; }
  .shiny-notification-close { min-width: 24px; min-height: 24px; text-align: center; }
  /* Messages: solid in both themes, errors above warnings above the rest; the page script places the panel
     (placeMessages). */
  .shiny-notification { overflow-wrap: anywhere; opacity: 1; flex: 0 0 auto; }
  #shiny-notification-panel { display: flex; flex-direction: column; overflow-y: auto; }
  .shiny-notification-warning { order: -1; }
  .shiny-notification-error { order: -2; }
  @media (prefers-reduced-motion: reduce) { .stepper-circle.current { animation: none !important; } }
  .msr-visually-hidden {
    position: absolute; width: 1px; height: 1px; overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap;
  }

  /* G4-02: button texts wrap inside their buttons. */
  .content-wrapper .btn, .modal .btn { white-space: normal; height: auto; max-width: 100%; }

  /* G4-07: the log box is as high as its header when closed and goes away with the menu. */
  #log-terminal-wrapper { width: 210px; }
  #log-terminal-wrapper:not(.msr-open) { height: auto !important; }
  #log-terminal-wrapper:not(.msr-open) #log-terminal-panel { height: auto; }
  button#log-terminal-header { display: block; width: 100%; text-align: left; border-width: 0 0 1px 0; color: #ecf0f1; font-weight: bold; }
  body.sidebar-collapse #log-terminal-wrapper { display: none; }
  @media (max-width: 767px) { body:not(.sidebar-open) #log-terminal-wrapper { display: none; } }
  "
}

#' The page script: keyboard use of the tiles and tabs, the roles of windows and messages, the names the page library
#' leaves out. Each pass only writes what differs, so the observer that calls it settles.
#' @noRd
appAccessibilityScript <- function() {
  "
  (function() {
    function set(el, name, value) { if (el && el.getAttribute(name) !== value) el.setAttribute(name, value); }

    function markTables() {
      // G5-20: an area a table scrolls in sideways is reached with Tab and has a name.
      document.querySelectorAll('.dataTables_scrollBody, .dt-scroll-body, .table-responsive, .datatables, ' +
          '.shiny-html-output').forEach(function(box) {
        if (!box.matches('.dataTables_scrollBody, .dt-scroll-body') &&
            !(box.querySelector('table') && box.scrollWidth > box.clientWidth + 1 &&
              /auto|scroll/.test(getComputedStyle(box).overflowX))) return;
        set(box, 'tabindex', '0');
        set(box, 'role', 'region');
        if (!box.getAttribute('aria-label')) set(box, 'aria-label', 'Table: scrolls sideways with the arrow keys');
      });
    }

    function markPage() {
      // G5-02: the tiles are buttons with a pressed state (a disabled tile is left out).
      document.querySelectorAll('.omic-selection-box:not(.disabled)').forEach(function(box) {
        set(box, 'role', 'button');
        set(box, 'tabindex', '0');
        set(box, 'aria-pressed', box.classList.contains('selected') ? 'true' : 'false');
      });
      // G5-03: tab lists drawn after page load get the roles the page library gives at load, which its arrow keys need.
      document.querySelectorAll('.content-wrapper ul.nav').forEach(function(list) {
        var links = list.querySelectorAll(':scope > li > a[data-toggle=tab], :scope > li > a[data-toggle=pill]');
        if (!links.length) return;
        set(list, 'role', 'tablist');
        links.forEach(function(a) {
          var open = a.parentElement.classList.contains('active');
          set(a.parentElement, 'role', 'presentation');
          set(a, 'role', 'tab');
          set(a, 'aria-selected', open ? 'true' : 'false');
          if (open && a.getAttribute('tabindex') === '-1') a.setAttribute('tabindex', '0');
        });
      });
      // G5-10: only the open entry of the left menu is marked as current.
      document.querySelectorAll('.sidebar-menu a[data-toggle=tab]').forEach(function(a) {
        var open = a.parentElement.classList.contains('active');
        if (open) set(a, 'aria-current', 'page'); else a.removeAttribute('aria-current');
        a.removeAttribute('aria-selected');
      });
      // G5-18: one main region and a first-level heading on each page.
      set(document.querySelector('.content-wrapper section.content'), 'role', 'main');
      document.querySelectorAll('.tab-pane[id^=shiny-tab-]').forEach(function(pane) {
        var heading = pane.querySelector('h2');
        if (heading) { set(heading, 'role', 'heading'); set(heading, 'aria-level', '1'); }
      });
      // G5-19: names for the two assay file boxes, no Tab stop on an empty text output, the theme switch's state.
      document.querySelectorAll('input[type=file][id$=assay1_file_std]').forEach(function(el) {
        set(el, 'aria-label', 'Data file for the first assay');
      });
      document.querySelectorAll('input[type=file][id$=assay2_file_std]').forEach(function(el) {
        set(el, 'aria-label', 'Data file for the second assay (optional)');
      });
      document.querySelectorAll('pre.shiny-text-output').forEach(function(el) {
        set(el, 'tabindex', el.textContent.length ? '0' : '-1');
      });
      var theme = document.getElementById('dark_mode_toggle');
      if (theme) {
        set(theme, 'role', 'button');
        set(theme, 'aria-label', 'Dark theme');
        set(theme, 'aria-pressed', document.body.classList.contains('dark-mode') ? 'true' : 'false');
      }
      // G5-13: the progress of the UniProt lookup.
      document.querySelectorAll('[role=progressbar]').forEach(function(bar) {
        if (!bar.hasAttribute('aria-label')) bar.setAttribute('aria-label', 'Progress');
        var width = parseFloat(bar.style.width);
        set(bar, 'aria-valuemin', '0');
        set(bar, 'aria-valuemax', '100');
        if (!isNaN(width)) set(bar, 'aria-valuenow', String(Math.round(width)));
      });
      document.querySelectorAll('[id$=uniprot_progress_text]').forEach(function(el) { set(el, 'role', 'status'); });
      // G5-08: the close mark of a message is a button.
      document.querySelectorAll('.shiny-notification-close').forEach(function(x) {
        set(x, 'role', 'button');
        set(x, 'tabindex', '0');
        set(x, 'aria-label', 'Close message');
      });
    }

    // G5-08: each message is copied into a hidden box that screen readers announce (errors into the alert box).
    var said = new WeakMap();
    function announce() {
      document.querySelectorAll('.shiny-notification').forEach(function(note) {
        var content = note.querySelector('.shiny-notification-content') || note;
        var text = content.textContent.trim();
        if (!text || said.get(note) === text) return;
        said.set(note, text);
        var id = note.classList.contains('shiny-notification-error') ? 'msr-announce-error' : 'msr-announce';
        var box = document.getElementById(id);
        if (box) box.textContent = text;
      });
    }

    // Where the messages stand: below the header and never over a page's action bar; a tall stack scrolls. No message
    // is ever hidden or delayed.
    function placeMessages() {
      var panel = document.getElementById('shiny-notification-panel');
      if (!panel) return;
      var header = document.querySelector('.main-header');
      var top = Math.max(header ? header.getBoundingClientRect().bottom : 0, 0) + 4;
      // zoomed in or in a narrow window the panel reaches under the step list: it starts below that list
      var left = panel.getBoundingClientRect().left;
      document.querySelectorAll('.omic-step-word').forEach(function(word) {
        var list = word.closest('.nav');
        if (!list || !list.getClientRects().length) return;
        var at = list.getBoundingClientRect();
        if (at.right > left && at.bottom > top && at.top < window.innerHeight / 2) top = at.bottom + 4;
      });
      var height = window.innerHeight, bottom = 0, room = height - top;
      var bar = Array.from(document.querySelectorAll('.omic-bar')).filter(function(x) { return x.getClientRects().length > 0; })[0];
      if (bar) {
        var box = bar.getBoundingClientRect();
        if (box.bottom > top && box.top < height) {
          var under = height - box.bottom - 4, over = box.top - top - 4;
          if (under >= over) { room = under; } else { bottom = height - box.top + 4; room = over; }
        }
      }
      var place = { bottom: Math.round(bottom) + 'px', maxHeight: Math.round(Math.max(room, 90)) + 'px' };
      Object.keys(place).forEach(function(key) { if (panel.style[key] !== place[key]) panel.style[key] = place[key]; });
    }

    // G5-09: the folder window is not a window of the page library. It gets the focus and keeps it (the setup window
    // behind it would take it back), with a role and a name; the focus returns to the button that opened it.
    var folderOpener = null;
    var beforeFolder = null;
    document.addEventListener('focusin', function(e) {
      if (!e.target.closest('.sF-modalContainer')) beforeFolder = e.target;
    });
    function folderWindow() {
      var open = document.querySelector('.sF-modalContainer.in');
      if (!open) {
        if (folderOpener && !document.querySelector('.sF-modalContainer')) {
          if (document.contains(folderOpener)) folderOpener.focus();
          folderOpener = null;
        }
        return;
      }
      if (open.getAttribute('role') === 'dialog') return;
      folderOpener = beforeFolder;
      open.setAttribute('role', 'dialog');
      open.setAttribute('aria-modal', 'true');
      var title = open.querySelector('.modal-title');
      open.setAttribute('aria-label', title ? title.textContent.trim() : 'Choose a folder');
      open.setAttribute('tabindex', '-1');
      open.addEventListener('focusin', function(e) { e.stopPropagation(); });
      open.addEventListener('keydown', function(e) {
        if (e.key !== 'Tab') return;
        var stops = Array.from(open.querySelectorAll('button, input, select, a[href], [tabindex]')).filter(function(x) {
          return !x.disabled && x.tabIndex >= 0 && x.offsetParent !== null;
        });
        if (!stops.length) return;
        var at = stops.indexOf(document.activeElement);
        var next = e.shiftKey ? (at <= 0 ? stops.length - 1 : at - 1) : (at < 0 || at === stops.length - 1 ? 0 : at + 1);
        e.preventDefault();
        stops[next].focus();
      });
      open.focus();
    }

    // G5-09: what had the focus is gone or hidden (a window closed onto another page, a message closed). The focus goes
    // to the heading of the page shown, so that Tab goes on from there.
    function focusLost() {
      var at = document.activeElement;
      return !at || at === document.body || at.getClientRects().length === 0;
    }
    function focusPage() {
      if (!focusLost() || document.querySelector('.modal.in, .modal.show, .sF-modalContainer')) return;
      var pane = Array.from(document.querySelectorAll('.tab-pane[id^=shiny-tab-]')).find(function(p) {
        return p.getClientRects().length > 0;
      });
      var heading = pane && pane.querySelector('h2');
      if (!heading) return;
      if (!heading.hasAttribute('tabindex')) heading.setAttribute('tabindex', '-1');
      heading.focus();
    }

    var pending = false;
    function schedule() {
      if (pending) return;
      pending = true;
      window.setTimeout(function() { pending = false; markPage(); markTables(); announce(); folderWindow(); placeMessages(); }, 50);
    }

    function start() {
      [['msr-announce', 'status'], ['msr-announce-error', 'alert']].forEach(function(spec) {
        var box = document.createElement('div');
        box.id = spec[0];
        box.className = 'msr-visually-hidden';
        box.setAttribute('role', spec[1]);
        document.body.appendChild(box);
      });
      new MutationObserver(schedule).observe(document.body,
        { childList: true, subtree: true, characterData: true, attributes: true, attributeFilter: ['class', 'style'] });
      schedule();
      window.addEventListener('scroll', schedule, true);
      window.addEventListener('resize', schedule);

      var outside = null;
      document.addEventListener('focusin', function(e) {
        if (!e.target.closest('.shiny-notification, .modal, .sF-modalContainer')) outside = e.target;
      });

      // Enter and Space press the tiles and the close mark of a message.
      document.addEventListener('keydown', function(e) {
        var el = e.target;
        if ((e.key === 'Enter' || e.key === ' ') && el.matches &&
            el.matches('.omic-selection-box[role=button], .shiny-notification-close')) {
          e.preventDefault();
          if (e.repeat) return;
          el.click();
          // The message goes after its fade: then the next message's mark, or where the focus was before.
          if (el.classList.contains('shiny-notification-close')) window.setTimeout(function() {
            if (!focusLost()) return;
            var mark = document.querySelector('.shiny-notification-close');
            if (mark) mark.focus();
            else if (outside && document.contains(outside) && outside.getClientRects().length) outside.focus();
            else focusPage();
          }, 700);
        }
      });
      // G5-09: Escape means Cancel in a window that only asks. Windows without such a button stay open.
      document.addEventListener('keydown', function(e) {
        if (e.key !== 'Escape') return;
        var folder = document.querySelector('.sF-modalContainer');
        if (folder) {
          e.preventDefault();
          var close = folder.querySelector('#sF-cancelButton');
          if (close && folder.classList.contains('in')) close.click();
          return;
        }
        var modal = document.getElementById('shiny-modal');
        if (!modal) return;
        var cancel = modal.querySelector('.modal-footer [data-dismiss=modal], .modal-footer [data-bs-dismiss=modal], .modal-footer .msr-cancel');
        if (cancel) { e.preventDefault(); cancel.click(); }
      });

      if (!window.jQuery) return;
      // G5-09: a window has a role and a name, and the focus goes back to what opened it.
      var opener = null;
      document.addEventListener('focusin', function(e) {
        if (!e.target.closest('#shiny-modal-wrapper, .modal')) opener = e.target;
      });
      window.jQuery(document).on('shown.bs.modal', function() {
        var modal = document.getElementById('shiny-modal');
        if (!modal) return;
        set(modal, 'role', 'dialog');
        set(modal, 'aria-modal', 'true');
        var title = modal.querySelector('.modal-title');
        if (title) {
          if (!title.id) title.id = 'msr-modal-title';
          set(modal, 'aria-labelledby', title.id);
        }
        if (!modal.contains(document.activeElement)) { set(modal, 'tabindex', '-1'); modal.focus(); }
      });
      window.jQuery(document).on('hidden.bs.modal', function() {
        window.setTimeout(function() {
          if (!document.querySelector('.modal.in, .modal.show') && opener && document.contains(opener) &&
              opener.offsetParent !== null && !opener.disabled) opener.focus();
          else focusPage();
        }, 50);
      });
      window.jQuery(document).on('shown.bs.tab', function() {
        schedule();
        window.setTimeout(focusPage, 300);
      });
      // G4-07: the log header says whether the box is open.
      window.jQuery(document).on('click', '#log-terminal-header', function() {
        var wrapper = document.getElementById('log-terminal-wrapper');
        var open = !wrapper.classList.contains('msr-open');
        wrapper.classList.toggle('msr-open', open);
        set(this, 'aria-expanded', open ? 'true' : 'false');
      });
    }
    if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
  })();
  "
}

#' The head tags that carry the style rules and the page script.
#' @noRd
appAccessibilityHead <- function() {
  shiny::tags$head(
    shiny::tags$style(shiny::HTML(appAccessibilityCss())),
    shiny::tags$script(shiny::HTML(appAccessibilityScript()))
  )
}
