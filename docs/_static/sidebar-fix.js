/**
 * Workaround for duplicate sidebar toggle buttons when sphinx-book-theme is
 * built with pydata-sphinx-theme >= 0.17 (upstream sphinx-book-theme #999).
 *
 * pydata-sphinx-theme renders hidden .primary-toggle / .secondary-toggle
 * buttons inside <header id="pst-header"> before sphinx-book-theme's visible
 * buttons in .bd-header-article. Because both theme scripts bind listeners
 * with document.querySelector() (matching only the first/hidden button),
 * clicks on the visible article-header buttons never reach those handlers.
 *
 * Listening on document in the bubble phase is future-proof:
 * - If only one toggle exists (older pydata-sphinx-theme), this is a no-op.
 * - If a future theme release attaches handlers directly to the visible
 *   button, those handlers call stopPropagation()/stopImmediatePropagation(),
 *   so the event never reaches this fallback listener.
 */
(function () {
  "use strict";

  var forwarding = false;

  document.addEventListener("click", function (event) {
    if (forwarding || !event.target || !event.target.closest) {
      return;
    }

    var selectors = [".primary-toggle", ".secondary-toggle"];
    for (var i = 0; i < selectors.length; i++) {
      var selector = selectors[i];
      var clicked = event.target.closest(selector);
      if (!clicked) {
        continue;
      }

      var buttons = document.querySelectorAll(selector);
      if (buttons.length > 1 && clicked !== buttons[0]) {
        event.preventDefault();
        event.stopPropagation();

        forwarding = true;
        try {
          buttons[0].click();
        } finally {
          forwarding = false;
        }

        // Match sphinx-book-theme's desktop blur behavior so the Bootstrap
        // tooltip doesn't remain stuck open after toggling the sidebar.
        if (
          selector === ".primary-toggle" &&
          window.matchMedia("(min-width: 992px)").matches
        ) {
          clicked.blur();
        }
      }
      return;
    }
  });
})();
