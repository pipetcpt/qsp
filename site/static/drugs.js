// Filter box for the drug index (drugs/index.html). Every drug is already listed in the
// HTML by ATC class; this script only hides the ones that do not match what is typed.
(function () {
  var root = document.getElementById("drugs");
  var input = document.getElementById("dq");
  if (!root || !input) return;

  var count = document.getElementById("dq-n"), empty = document.getElementById("dq-empty");
  var items = Array.prototype.slice.call(root.querySelectorAll("li[data-s]"));
  var rows = Array.prototype.slice.call(root.querySelectorAll("[data-atc4]"));
  var blocks = Array.prototype.slice.call(root.querySelectorAll("[data-atc2]"));
  var secs = Array.prototype.slice.call(root.querySelectorAll("[data-atc-sec]"));
  var top = root.querySelector(".top-drugs");
  var total = items.length;

  function norm(s) {
    return s.toLowerCase().normalize("NFKD").replace(/[\u0300-\u036f]/g, "").replace(/\s+/g, " ").trim();
  }
  function anyShown(el) { return !!el.querySelector("li[data-s]:not([hidden])"); }

  function render() {
    var terms = norm(input.value).split(" ").filter(Boolean), shown = 0;
    items.forEach(function (li) {
      var s = li.dataset.s, ok = true;
      for (var i = 0; i < terms.length; i++) if (s.indexOf(terms[i]) === -1) { ok = false; break; }
      li.hidden = !ok;
      if (ok) shown++;
    });
    [rows, blocks, secs].forEach(function (list) {
      list.forEach(function (el) { el.hidden = !anyShown(el); });
    });
    if (top) top.hidden = terms.length > 0;
    count.textContent = shown === total ? total + " drugs" : shown + " of " + total + " drugs";
    empty.hidden = shown !== 0;
    var p = new URLSearchParams(location.search);
    if (input.value.trim()) p.set("q", input.value.trim()); else p.delete("q");
    var qs = p.toString();
    history.replaceState(null, "", location.pathname + (qs ? "?" + qs : "") + location.hash);
  }

  var timer;
  input.addEventListener("input", function () { clearTimeout(timer); timer = setTimeout(render, 60); });
  var q = new URLSearchParams(location.search).get("q");
  if (q) { input.value = q; render(); }
})();
