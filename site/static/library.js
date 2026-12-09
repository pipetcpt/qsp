// Search, filter and sort for the model gallery. The full list is in the HTML,
// so the page works without this script; it only hides and reorders cards.
(function () {
  var grid = document.getElementById("grid");
  if (!grid) return;
  var cards = Array.prototype.slice.call(grid.children);
  var total = cards.length;
  var q = document.getElementById("q");
  var sort = document.getElementById("sort");
  var count = document.getElementById("count");
  var empty = document.getElementById("empty");
  var chips = Array.prototype.slice.call(document.querySelectorAll(".chip[data-filter]"));
  var cat = "all";
  var sortedBy = "name";

  function norm(s) {
    return s.toLowerCase().normalize("NFKD").replace(/[̀-ͯ]/g, "").replace(/\s+/g, " ").trim();
  }

  var compare = {
    name: function (a, b) { return a.dataset.name < b.dataset.name ? -1 : a.dataset.name > b.dataset.name ? 1 : 0; },
    added: function (a, b) { return (+b.dataset.added - +a.dataset.added) || compare.name(a, b); },
    nodes: function (a, b) { return (+b.dataset.nodes - +a.dataset.nodes) || compare.name(a, b); },
    states: function (a, b) { return (+b.dataset.states - +a.dataset.states) || compare.name(a, b); }
  };

  function update(fromUser) {
    var terms = norm(q.value).split(" ").filter(Boolean);
    var shown = 0;
    cards.forEach(function (c) {
      var ok = (cat === "all" || c.dataset.cat === cat) &&
        terms.every(function (t) { return c.dataset.search.indexOf(t) !== -1; });
      c.hidden = !ok;
      if (ok) shown++;
    });
    chips.forEach(function (ch) { ch.setAttribute("aria-pressed", String(ch.dataset.filter === cat)); });
    if (sort.value !== sortedBy) {
      sortedBy = sort.value;
      var frag = document.createDocumentFragment();
      cards.slice().sort(compare[sortedBy]).forEach(function (c) { frag.appendChild(c); });
      grid.appendChild(frag);
    }
    count.textContent = shown === total ? total + " models" : "Showing " + shown + " of " + total + " models";
    empty.hidden = shown !== 0;
    if (fromUser) {
      var p = new URLSearchParams();
      if (q.value.trim()) p.set("q", q.value.trim());
      if (cat !== "all") p.set("cat", cat);
      if (sortedBy !== "name") p.set("sort", sortedBy);
      var s = p.toString();
      history.replaceState(null, "", location.pathname + (s ? "?" + s : "") + location.hash);
    }
  }

  var params = new URLSearchParams(location.search);
  if (params.get("q")) q.value = params.get("q");
  if (params.get("cat") && chips.some(function (c) { return c.dataset.filter === params.get("cat"); })) cat = params.get("cat");
  if (params.get("sort") && compare[params.get("sort")]) sort.value = params.get("sort");

  var timer;
  q.addEventListener("input", function () { clearTimeout(timer); timer = setTimeout(function () { update(true); }, 80); });
  sort.addEventListener("change", function () { update(true); });
  chips.forEach(function (ch) {
    ch.addEventListener("click", function () { cat = ch.dataset.filter; update(true); });
  });
  document.getElementById("clear").addEventListener("click", function () {
    q.value = ""; cat = "all"; update(true); q.focus();
  });
  update(false);
})();
