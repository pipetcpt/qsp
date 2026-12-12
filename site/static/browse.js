// Filters, search, sort and layout for the model browser (models/index.html).
// Every card is already in the HTML, grouped by therapeutic area, so the page
// reads fine without this script; it only hides, counts and reorders cards.
(function () {
  var root = document.getElementById("browser");
  if (!root) return;

  var $ = function (sel, el) { return (el || root).querySelector(sel); };
  var $$ = function (sel, el) { return Array.prototype.slice.call((el || root).querySelectorAll(sel)); };

  var sectionsEl = $("#sections"), flat = $("#flat"), count = $("#count"), empty = $("#empty");
  var active = $("#active"), q = $("#q"), sort = $("#sort"), rail = $("#rail"), railN = $("#rail-n");
  var drugIn = $("#drug");
  // Drug names from the datalist: name (lower case) -> key, and key -> name.
  var drugKey = {}, drugName = {};
  $$("#drug-list option").forEach(function (o) {
    drugKey[o.value.toLowerCase()] = o.dataset.key;
    drugName[o.dataset.key] = o.value;
  });
  var sections = $$(".res-sec");
  var cards = $$("#sections .card");
  var total = cards.length;

  function norm(s) {
    return s.toLowerCase().normalize("NFKD").replace(/[̀-ͯ]/g, "").replace(/\s+/g, " ").trim();
  }
  function words(s) { return s ? s.split(" ") : []; }

  cards.forEach(function (c) {
    c._home = c.parentNode;
    c._types = words(c.dataset.types);
    c._rx = words(c.dataset.rx);
    c._atc = words(c.dataset.atc);
    c._drugs = words(c.dataset.drugs);
    c._search = c.dataset.search;
  });

  var state = { q: "", area: "", group: "", type: [], rare: false, valid: false, rx: [], atc: [], drug: "",
                sort: "area", view: "cards" };
  var DEFAULT = JSON.stringify(state);
  var layout = "area";

  function terms() { return norm(state.q).split(" ").filter(Boolean); }
  function hasAny(list, wanted) {
    for (var i = 0; i < wanted.length; i++) if (list.indexOf(wanted[i]) !== -1) return true;
    return false;
  }
  // Does card c pass every filter except the facet named in skip?
  function pass(c, skip, T) {
    if (skip !== "area" && state.area && c.dataset.area !== state.area) return false;
    if (skip !== "area" && skip !== "group" && state.group && c.dataset.group !== state.group) return false;
    if (skip !== "type" && state.type.length && !hasAny(c._types, state.type)) return false;
    if (skip !== "rare" && state.rare && c.dataset.rare !== "1") return false;
    if (skip !== "valid" && state.valid && c.dataset.valid !== "1") return false;
    if (skip !== "rx" && state.rx.length && !hasAny(c._rx, state.rx)) return false;
    if (skip !== "atc" && state.atc.length && !hasAny(c._atc, state.atc)) return false;
    if (state.drug && c._drugs.indexOf(state.drug) === -1) return false;
    for (var i = 0; i < T.length; i++) if (c._search.indexOf(T[i]) === -1) return false;
    return true;
  }

  var compare = {
    name: function (a, b) { return a.dataset.name < b.dataset.name ? -1 : a.dataset.name > b.dataset.name ? 1 : 0; },
    added: function (a, b) { return (+b.dataset.added - +a.dataset.added) || compare.name(a, b); },
    validated: function (a, b) { return (+b.dataset.vdate - +a.dataset.vdate) || compare.name(a, b); },
    nodes: function (a, b) { return (+b.dataset.nodes - +a.dataset.nodes) || compare.name(a, b); },
    states: function (a, b) { return (+b.dataset.states - +a.dataset.states) || compare.name(a, b); }
  };

  function setCount(input, n) {
    var label = input.closest("label");
    label.querySelector("[data-n]").textContent = n;
    label.classList.toggle("zero", n === 0 && !input.checked);
  }

  function updateCounts(T) {
    var byArea = {}, allAreas = 0, byGroup = {}, allGroup = 0, types = {}, rx = {}, atc = {}, rare = 0, valid = 0;
    cards.forEach(function (c) {
      if (pass(c, "area", T)) { allAreas++; byArea[c.dataset.area] = (byArea[c.dataset.area] || 0) + 1; }
      if (state.area && c.dataset.area === state.area && pass(c, "group", T)) {
        allGroup++; byGroup[c.dataset.group] = (byGroup[c.dataset.group] || 0) + 1;
      }
      if (pass(c, "type", T)) c._types.forEach(function (t) { types[t] = (types[t] || 0) + 1; });
      if (pass(c, "rx", T)) c._rx.forEach(function (r) { rx[r] = (rx[r] || 0) + 1; });
      if (pass(c, "atc", T)) c._atc.forEach(function (a) { atc[a] = (atc[a] || 0) + 1; });
      if (c.dataset.rare === "1" && pass(c, "rare", T)) rare++;
      if (c.dataset.valid === "1" && pass(c, "valid", T)) valid++;
    });
    $$('input[name="area"]').forEach(function (i) { setCount(i, i.value ? byArea[i.value] || 0 : allAreas); });
    if (state.area) {
      $$('input[data-facet="group"]', $('.subopts[data-area="' + state.area + '"]')).forEach(function (i) {
        setCount(i, i.value ? byGroup[i.value] || 0 : allGroup);
      });
    }
    $$('input[name="type"]').forEach(function (i) { setCount(i, types[i.value] || 0); });
    $$('input[name="rx"]').forEach(function (i) { setCount(i, rx[i.value] || 0); });
    $$('input[name="atc"]').forEach(function (i) { setCount(i, atc[i.value] || 0); });
    $$('input[name="rare"]').forEach(function (i) { setCount(i, rare); });
    $$('input[name="valid"]').forEach(function (i) { setCount(i, valid); });
  }

  function labelOf(input) { return input.closest("label").querySelector(".opt-l").textContent; }

  function activeFilters() {
    var list = [];
    if (state.q.trim()) list.push({ k: "q", v: "", label: "Search: “" + state.q.trim() + "”" });
    if (state.drug) list.push({ k: "drug", v: state.drug, label: "Drug: " + drugName[state.drug] });
    if (state.area) {
      list.push({ k: "area", v: state.area, label: labelOf($('input[name="area"][value="' + state.area + '"]')) });
      if (state.group) {
        var g = $('.subopts[data-area="' + state.area + '"] input[value="' + state.group + '"]');
        list.push({ k: "group", v: state.group, label: labelOf(g) });
      }
    }
    state.type.forEach(function (t) { list.push({ k: "type", v: t, label: labelOf($('input[name="type"][value="' + t + '"]')) }); });
    if (state.rare) list.push({ k: "rare", v: "1", label: "Rare diseases" });
    if (state.valid) list.push({ k: "valid", v: "1", label: "Validated" });
    state.atc.forEach(function (a) { list.push({ k: "atc", v: a, label: (a === "none" ? "" : "ATC " + a.toUpperCase() + ": ") + labelOf($('input[name="atc"][value="' + a + '"]')) }); });
    state.rx.forEach(function (r) { list.push({ k: "rx", v: r, label: labelOf($('input[name="rx"][value="' + r + '"]')) }); });
    return list;
  }

  function renderActive() {
    var list = activeFilters();
    active.hidden = !list.length;
    active.innerHTML = "";
    list.forEach(function (f) {
      var b = document.createElement("button");
      b.type = "button";
      b.className = "pill";
      b.dataset.k = f.k;
      b.dataset.v = f.v;
      b.innerHTML = '<span></span><span aria-hidden="true" class="pill-x">×</span>';
      b.firstChild.textContent = f.label;
      b.setAttribute("aria-label", "Remove filter: " + f.label);
      active.appendChild(b);
    });
    if (list.length > 1) {
      var c = document.createElement("button");
      c.type = "button";
      c.className = "pill-clear";
      c.textContent = "Clear all";
      c.dataset.k = "all";
      active.appendChild(c);
    }
    railN.textContent = list.length ? "(" + list.length + ")" : "";
  }

  function arrange() {
    if (state.sort === "area") {
      if (layout !== "area") {
        cards.forEach(function (c) { c._home.appendChild(c); });
        flat.hidden = true;
        sectionsEl.hidden = false;
        layout = "area";
      }
      sections.forEach(function (sec) {
        var k = 0;
        $$(".card", sec).forEach(function (c) { if (!c.hidden) k++; });
        sec.hidden = k === 0;
        $("[data-sec-n]", sec).textContent = k;
      });
    } else if (layout !== state.sort) {
      var frag = document.createDocumentFragment();
      cards.slice().sort(compare[state.sort]).forEach(function (c) { frag.appendChild(c); });
      flat.appendChild(frag);
      flat.hidden = false;
      sectionsEl.hidden = true;
      layout = state.sort;
    }
  }

  function writeURL() {
    var p = new URLSearchParams();
    if (state.q.trim()) p.set("q", state.q.trim());
    if (state.area) p.set("area", state.area);
    if (state.group) p.set("group", state.group);
    if (state.type.length) p.set("type", state.type.join(","));
    if (state.rare) p.set("rare", "1");
    if (state.valid) p.set("valid", "1");
    if (state.drug) p.set("drug", state.drug);
    if (state.atc.length) p.set("atc", state.atc.join(","));
    if (state.rx.length) p.set("rx", state.rx.join(","));
    if (state.sort !== "area") p.set("sort", state.sort);
    if (state.view !== "cards") p.set("view", state.view);
    var s = p.toString();
    history.replaceState(null, "", location.pathname + (s ? "?" + s : ""));
  }

  function render(fromUser) {
    var T = terms(), shown = 0;
    cards.forEach(function (c) {
      var ok = pass(c, "", T);
      c.hidden = !ok;
      if (ok) shown++;
    });
    updateCounts(T);
    arrange();
    root.classList.toggle("is-list", state.view === "list");
    $$(".seg button").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.view === state.view)); });
    count.textContent = shown === total ? total + " models" : "Showing " + shown + " of " + total + " models";
    empty.hidden = shown !== 0;
    renderActive();
    if (fromUser) writeURL();
  }

  // Put the inputs in line with state (after reading the URL, removing a pill or clearing).
  function syncInputs() {
    q.value = state.q;
    drugIn.value = state.drug ? drugName[state.drug] : "";
    sort.value = state.sort;
    $$('input[name="area"]').forEach(function (i) { i.checked = i.value === state.area; });
    $$(".subopts").forEach(function (box) {
      var mine = box.dataset.area === state.area;
      box.hidden = !mine;
      $$("input", box).forEach(function (i) { i.checked = mine ? i.value === state.group : i.value === ""; });
    });
    $$('input[name="type"]').forEach(function (i) { i.checked = state.type.indexOf(i.value) !== -1; });
    $$('input[name="rx"]').forEach(function (i) { i.checked = state.rx.indexOf(i.value) !== -1; });
    $$('input[name="atc"]').forEach(function (i) { i.checked = state.atc.indexOf(i.value) !== -1; });
    $$('input[name="rare"]').forEach(function (i) { i.checked = state.rare; });
    $$('input[name="valid"]').forEach(function (i) { i.checked = state.valid; });
  }

  function checked(name) {
    return $$('input[name="' + name + '"]:checked').map(function (i) { return i.value; });
  }

  // ---- read the URL ----
  var params = new URLSearchParams(location.search);
  function valid(name, v) { return !!$('input[name="' + name + '"][value="' + v.replace(/"/g, "") + '"]'); }
  if (params.get("q")) state.q = params.get("q");
  var pa = params.get("area") || "";
  if (pa && valid("area", pa)) {
    state.area = pa;
    var pg = params.get("group") || "";
    if (pg && valid("group-" + pa, pg)) state.group = pg;
  }
  (params.get("type") || "").split(",").forEach(function (t) { if (t && valid("type", t)) state.type.push(t); });
  (params.get("rx") || "").split(",").forEach(function (r) { if (r && valid("rx", r)) state.rx.push(r); });
  (params.get("atc") || "").split(",").forEach(function (a) { if (a && valid("atc", a)) state.atc.push(a); });
  if (drugName[params.get("drug")]) state.drug = params.get("drug");
  state.rare = params.get("rare") === "1";
  state.valid = params.get("valid") === "1";
  if (compare[params.get("sort")]) state.sort = params.get("sort");
  if (params.get("view") === "list") state.view = "list";

  // ---- events ----
  var timer;
  q.addEventListener("input", function () {
    clearTimeout(timer);
    timer = setTimeout(function () { state.q = q.value; render(true); }, 80);
  });
  sort.addEventListener("change", function () { state.sort = sort.value; render(true); });
  // The drug box filters once its text is a whole drug name (picked from the list or typed); clearing it removes the filter.
  function pickDrug() {
    var v = drugIn.value.trim().toLowerCase(), key = v ? drugKey[v] || "" : "";
    if (v && !key) return;
    if (key === state.drug) return;
    state.drug = key;
    render(true);
  }
  drugIn.addEventListener("input", pickDrug);
  drugIn.addEventListener("change", pickDrug);
  root.addEventListener("change", function (ev) {
    var i = ev.target;
    if (!i.dataset || !i.dataset.facet) return;
    var f = i.dataset.facet;
    if (f === "area") { state.area = i.value; state.group = ""; syncInputs(); }
    else if (f === "group") state.group = i.value;
    else if (f === "type") state.type = checked("type");
    else if (f === "rx") state.rx = checked("rx");
    else if (f === "atc") state.atc = checked("atc");
    else if (f === "rare") state.rare = i.checked;
    else if (f === "valid") state.valid = i.checked;
    render(true);
  });
  $$(".seg button").forEach(function (b) {
    b.addEventListener("click", function () { state.view = b.dataset.view; render(true); });
  });
  function reset() {
    var keep = { sort: state.sort, view: state.view };
    state = JSON.parse(DEFAULT);
    state.sort = keep.sort;
    state.view = keep.view;
  }
  active.addEventListener("click", function (ev) {
    var b = ev.target.closest("button");
    if (!b) return;
    var k = b.dataset.k, v = b.dataset.v;
    if (k === "all") reset();
    else if (k === "q") state.q = "";
    else if (k === "area") { state.area = ""; state.group = ""; }
    else if (k === "group") state.group = "";
    else if (k === "rare") state.rare = false;
    else if (k === "valid") state.valid = false;
    else if (k === "drug") state.drug = "";
    else state[k] = state[k].filter(function (x) { return x !== v; });
    syncInputs();
    render(true);
    (active.querySelector("button") || q).focus();
  });
  $("#clear").addEventListener("click", function () { reset(); syncInputs(); render(true); q.focus(); });

  // The filter panel folds away on narrow screens.
  var narrow = window.matchMedia("(max-width: 900px)");
  function fold() { rail.open = !narrow.matches; }
  fold();
  if (narrow.addEventListener) narrow.addEventListener("change", fold);

  syncInputs();
  render(false);
})();
