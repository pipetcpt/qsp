// Pan and zoom for the mechanistic map on each model page.
(function () {
  var stage = document.querySelector(".viewer-stage");
  if (!stage) return;
  var img = stage.querySelector("img");
  var viewer = stage.closest(".viewer");
  var s = 1, x = 0, y = 0, fitScale = 1, touched = false;
  var MAX = 6;

  function apply() { img.style.transform = "translate(" + x + "px," + y + "px) scale(" + s + ")"; }
  function dims() { return [img.naturalWidth || img.width, img.naturalHeight || img.height]; }
  function box() { return stage.getBoundingClientRect(); }

  // Wide maps get a shorter canvas so the fitted map is not lost in white space.
  function sizeStage() {
    var d = dims();
    if (!d[0] || !d[1] || document.fullscreenElement || document.webkitFullscreenElement) { stage.style.height = ""; return; }
    var w = stage.clientWidth;
    var cap = Math.min(window.innerHeight * 0.76, 820);
    var want = Math.max(Math.min(window.innerHeight * 0.5, 360), Math.min(cap, w * d[1] / d[0] * 1.02 + 24));
    stage.style.height = Math.round(want) + "px";
  }

  function fit() {
    sizeStage();
    var d = dims(), r = box();
    if (!d[0] || !d[1] || !r.width) return;
    fitScale = Math.min(r.width / d[0], r.height / d[1]) * 0.96;
    s = fitScale;
    x = (r.width - d[0] * s) / 2;
    y = (r.height - d[1] * s) / 2;
    touched = false;
    apply();
  }

  function zoomAt(factor, cx, cy) {
    var next = Math.max(Math.min(fitScale, 1) * 0.5, Math.min(MAX, s * factor));
    var k = next / s;
    x = cx - (cx - x) * k;
    y = cy - (cy - y) * k;
    s = next;
    touched = true;
    apply();
  }

  function zoomCenter(factor) { var r = box(); zoomAt(factor, r.width / 2, r.height / 2); }

  if (img.complete && img.naturalWidth) fit(); else img.addEventListener("load", fit);
  window.addEventListener("resize", function () { if (!touched) fit(); });

  // Drag to pan, two fingers to pinch.
  var pts = new Map(), pinch = 0;
  function spread() { var v = Array.from(pts.values()); return Math.hypot(v[0][0] - v[1][0], v[0][1] - v[1][1]); }
  function middle() { var v = Array.from(pts.values()); return [(v[0][0] + v[1][0]) / 2, (v[0][1] + v[1][1]) / 2]; }

  stage.addEventListener("pointerdown", function (ev) {
    if (ev.button !== 0 && ev.pointerType === "mouse") return;
    stage.setPointerCapture(ev.pointerId);
    pts.set(ev.pointerId, [ev.clientX, ev.clientY]);
    if (pts.size === 2) pinch = spread();
    stage.classList.add("dragging");
  });
  stage.addEventListener("pointermove", function (ev) {
    if (!pts.has(ev.pointerId)) return;
    var prev = pts.get(ev.pointerId), cur = [ev.clientX, ev.clientY];
    pts.set(ev.pointerId, cur);
    if (pts.size === 1) {
      x += cur[0] - prev[0];
      y += cur[1] - prev[1];
      touched = true;
      apply();
    } else if (pts.size === 2) {
      var d = spread(), m = middle(), r = box();
      if (pinch) zoomAt(d / pinch, m[0] - r.left, m[1] - r.top);
      pinch = d;
    }
  });
  function release(ev) {
    pts.delete(ev.pointerId);
    if (pts.size < 2) pinch = 0;
    if (!pts.size) stage.classList.remove("dragging");
  }
  stage.addEventListener("pointerup", release);
  stage.addEventListener("pointercancel", release);

  // Ctrl/Cmd + wheel (and trackpad pinch, which arrives as ctrl + wheel) zooms; a plain wheel scrolls the page.
  stage.addEventListener("wheel", function (ev) {
    if (!ev.ctrlKey && !ev.metaKey) return;
    ev.preventDefault();
    var r = box();
    zoomAt(Math.exp(-ev.deltaY * 0.0025), ev.clientX - r.left, ev.clientY - r.top);
  }, { passive: false });

  // Safari trackpad pinch.
  var g0 = 1;
  stage.addEventListener("gesturestart", function (ev) { ev.preventDefault(); g0 = 1; });
  stage.addEventListener("gesturechange", function (ev) {
    ev.preventDefault();
    var r = box();
    zoomAt(ev.scale / g0, ev.clientX - r.left, ev.clientY - r.top);
    g0 = ev.scale;
  });

  stage.addEventListener("dblclick", function (ev) {
    var r = box();
    zoomAt(ev.shiftKey ? 0.5 : 2, ev.clientX - r.left, ev.clientY - r.top);
  });

  stage.addEventListener("keydown", function (ev) {
    var step = 80, handled = true;
    switch (ev.key) {
      case "ArrowLeft": x += step; break;
      case "ArrowRight": x -= step; break;
      case "ArrowUp": y += step; break;
      case "ArrowDown": y -= step; break;
      case "+": case "=": zoomCenter(1.25); return ev.preventDefault();
      case "-": case "_": zoomCenter(0.8); return ev.preventDefault();
      case "0": fit(); return ev.preventDefault();
      default: handled = false;
    }
    if (handled) { touched = true; apply(); ev.preventDefault(); }
  });

  function fullscreen() {
    if (document.fullscreenElement || document.webkitFullscreenElement) {
      (document.exitFullscreen || document.webkitExitFullscreen).call(document);
    } else {
      var req = viewer.requestFullscreen || viewer.webkitRequestFullscreen;
      if (req) req.call(viewer); else window.open(img.getAttribute("src"), "_blank");
    }
  }
  document.addEventListener("fullscreenchange", function () { setTimeout(fit, 50); });
  document.addEventListener("webkitfullscreenchange", function () { setTimeout(fit, 50); });

  viewer.querySelectorAll("[data-zoom]").forEach(function (b) {
    b.addEventListener("click", function () {
      var a = b.dataset.zoom;
      if (a === "in") zoomCenter(1.4);
      else if (a === "out") zoomCenter(1 / 1.4);
      else if (a === "fit") fit();
      else if (a === "full") fullscreen();
    });
  });
})();
