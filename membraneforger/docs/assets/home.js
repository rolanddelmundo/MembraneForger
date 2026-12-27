/* Landing page behaviour (overrides/home.html): full-screen view of any render, the turning movie, a reading progress
   bar and fade-up reveals. Without JavaScript the page shows the same pictures as a static layout; with "reduce motion"
   on, nothing moves with the scroll and a slider turns the movie instead. */
(function () {
  var home = document.querySelector(".mf-home");
  if (!home) return;
  var root = document.documentElement;
  var clamp = function (v) { return v < 0 ? 0 : v > 1 ? 1 : v; };

  /* A picture that does not exist yet (a lipid render not committed) hides its figure instead of showing a broken image. */
  home.querySelectorAll(".mf-lipids img").forEach(function (im) {
    var hide = function () { var f = im.closest("figure"); if (f) f.style.display = "none"; };
    if (im.complete && im.naturalWidth === 0 && im.getAttribute("src")) hide();
    im.addEventListener("error", hide);
  });

  /* Only same-origin image files are ever put into the full-screen view. */
  function safeImage(url) {
    try {
      var u = new URL(url, window.location.href);
      return u.origin === window.location.origin && /\.(jpe?g|png|webp)$/i.test(u.pathname) ? u.href : null;
    } catch (e) { return null; }
  }

  /* Full-screen view: select any render to open its largest copy. The picture clicked is the one shown for the current
     colour scheme (the other is display: none), so its data-full is the full-size file of that scheme. */
  var box = home.querySelector(".mf-lightbox");
  if (box && box.showModal) {
    var boxImg = box.querySelector("img"), boxCap = box.querySelector(".mf-lightbox-cap");
    home.querySelectorAll(".mf-zoom img").forEach(function (im) {
      im.setAttribute("tabindex", "0");
      im.setAttribute("role", "button");
      var open = function () {
        var fig = im.closest("figure");
        var cap = fig ? fig.querySelector("figcaption") : null;
        var first = safeImage(im.currentSrc || im.src);
        if (first) boxImg.src = first;
        var full = safeImage(im.getAttribute("data-full") || "");
        if (full) { var pre = new Image(); pre.onload = function () { boxImg.src = pre.src; }; pre.src = full; }
        boxImg.alt = im.alt;
        boxImg.classList.toggle("mf-opaque", im.classList.contains("mf-opaque"));
        boxCap.textContent = cap ? cap.textContent.trim() : im.alt;
        box.showModal();
      };
      im.addEventListener("click", open);
      im.addEventListener("keydown", function (e) { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); open(); } });
    });
    box.addEventListener("click", function () { box.close(); });
  }

  var reduced = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  var bar = null, revealed = [];
  if (!reduced) {
  root.classList.add("mf-motion");
  bar = document.createElement("div");
  bar.className = "mf-progress";
  bar.setAttribute("aria-hidden", "true");
  document.body.appendChild(bar);

  [".mf-home h2", ".mf-note", ".mf-strip > figure", ".mf-pipe > li", ".mf-cards > div", ".mf-lipids > figure",
   ".mf-stats > div", ".mf-reqs > a", ".mf-next > a", ".mf-check > li"].forEach(function (sel) {
    home.querySelectorAll(sel).forEach(function (el, i) {
      el.classList.add("mf-reveal");
      el.style.setProperty("--mf-delay", Math.min(i, 6) * 60 + "ms");
      revealed.push(el);
    });
  });
  if ("IntersectionObserver" in window) {
    var io = new IntersectionObserver(function (entries) {
      entries.forEach(function (e) { if (e.isIntersecting) { e.target.classList.add("is-in"); io.unobserve(e.target); } });
    }, { rootMargin: "0px 0px -6% 0px", threshold: 0.05 });
    revealed.forEach(function (el) { io.observe(el); });
  } else {
    revealed.forEach(function (el) { el.classList.add("is-in"); });
  }
  }

  /* Movie: scrolling picks the frame. The frames are fetched when the section comes near. Which directories are tried
     depends on the colour scheme (Material's data-md-color-scheme on the body): data-frame-dirs-light and
     data-frame-dirs-dark list that scheme's WebP sets (data-frame-ext, default webp), and data-frame-dirs lists the
     opaque JPEG sets (data-frame-fallback-ext, default jpg) that are tried last, or alone when no scheme sets exist.
     Only the current scheme's set is loaded; when the visitor toggles the scheme the other set replaces it. On phones
     (width 800 px or less) the small sets are tried first. */
  var movie = home.querySelector("[data-mf-movie]");
  var movieImg = movie ? movie.querySelector(".mf-movie-frame img") : null;
  var frames = [], shown = -1;
  var movieStart = null, slider = null;
  if (movie && movieImg) {
    var count = +movie.getAttribute("data-frame-count") || 0;
    if (reduced && count > 1) {
      slider = document.createElement("input");
      slider.type = "range"; slider.min = 0; slider.max = count - 1; slider.value = 0;
      slider.className = "mf-movie-slider";
      slider.setAttribute("aria-label", "Turn the system");
      slider.addEventListener("input", onScroll);
      movie.querySelector(".mf-movie-frame").insertAdjacentElement("afterend", slider);
      var hint = movie.querySelector(".mf-movie-hint");
      if (hint) { hint.textContent = "Drag the slider to turn it."; hint.classList.add("is-shown"); }
    }
    var split = function (v) { return (v || "").split(/\s+/).filter(Boolean); };
    var largeSet = /(1920|3840|wide)/;
    var smallFirst = function (list) {
      if (window.innerWidth > 800) return list;
      return list.filter(function (d) { return !largeSet.test(d); }).concat(list.filter(function (d) { return largeSet.test(d); }));
    };
    var scheme = function () { return document.body.getAttribute("data-md-color-scheme") === "slate" ? "dark" : "light"; };
    /* The movie plays the rendered files backwards: step 0 is the last file, the last step is frame_00. */
    var frameName = function (i, ext) { var n = count - 1 - i; return "frame_" + (n < 10 ? "0" : "") + n + "." + ext; };
    var movieSets = function () {
      var ext = movie.getAttribute("data-frame-ext") || "webp";
      var fext = movie.getAttribute("data-frame-fallback-ext") || "jpg";
      var sets = smallFirst(split(movie.getAttribute("data-frame-dirs-" + scheme()))).map(function (d) { return { dir: d, ext: ext, opaque: false }; });
      return sets.concat(smallFirst(split(movie.getAttribute("data-frame-dirs"))).map(function (d) { return { dir: d, ext: fext, opaque: true }; }));
    };
    /* The page ships the light first step (frame_47); in dark mode put the dark one there before the section is reached, so no opaque
       white frame is ever shown on the dark page. */
    (function () {
      var list = split(movie.getAttribute("data-frame-dirs-" + scheme()));
      var d = list.filter(function (x) { return /960/.test(x); })[0] || list[0];
      var u = d ? safeImage(d + frameName(0, movie.getAttribute("data-frame-ext") || "webp")) : null;
      if (u) movieImg.src = u;
    })();
    var token = 0;
    movieStart = function () {
      var mine = ++token, sets = movieSets();
      var tryDir = function (k) {
        if (mine !== token || k >= sets.length) return;
        var set = sets[k], first = safeImage(set.dir + frameName(0, set.ext));
        if (!first) { tryDir(k + 1); return; }
        var probe = new Image();
        probe.onload = function () {
          if (mine !== token) return;
          /* A large set on a slow connection: from how long the first frame took, estimate the whole set, and when it
             would take over 20 s (or the visitor asked to save data) use the next, smaller set instead. */
          if (k < sets.length - 1 && !set.checked) {
            var t = performance.getEntriesByName(probe.src)[0];
            var slow = false;
            if (t && t.encodedBodySize && t.duration > 0) slow = count * t.encodedBodySize / (t.encodedBodySize / t.duration) > 20000;
            var nc = navigator.connection;
            if (nc && (nc.saveData || /(^|-)2g$|^3g$/.test(nc.effectiveType || ""))) slow = true;
            if (slow && /1920|3840|wide/.test(set.dir)) { sets[k].checked = true; tryDir(k + 1); return; }
          }
          movie.classList.toggle("mf-movie--opaque", set.opaque);
          movieImg.src = probe.src;
          frames = []; shown = 0;
          for (var j = 0; j < count; j++) frames.push(new Image());
          /* Coarse to fine: every 12th frame first, then every 6th, 3rd and the rest. The browser queues the requests in
             this order, so whenever the visitor scrolls the nearest loaded frame is never far from the wanted one. */
          var order = [], seen = {};
          [12, 6, 3, 1].forEach(function (step) {
            for (var f = 0; f < count; f += step) if (!seen[f]) { seen[f] = 1; order.push(f); }
          });
          if (count && !seen[count - 1]) order.splice(2, 0, count - 1);
          order.forEach(function (f) {
            var im = frames[f], u = safeImage(set.dir + frameName(f, set.ext));
            im.onload = onScroll;
            if (u) im.src = u;
          });
          update();
        };
        probe.onerror = function () { tryDir(k + 1); };
        probe.src = first;
      };
      tryDir(0);
    };
    /* The section follows the hero, so being near it is not enough to fetch the frames: a visitor who never scrolls does
       not download them. They start with the first scroll near the section, or as soon as part of it is on screen. */
    var movieOn = false;
    var go = function () { if (!movieOn) { movieOn = true; movieStart(); } };
    if ("IntersectionObserver" in window) {
      var mo = new IntersectionObserver(function (es) {
        if (!es[es.length - 1].isIntersecting) return;
        mo.disconnect();
        if (window.scrollY > 0) go(); else window.addEventListener("scroll", go, { passive: true, once: true });
      }, { rootMargin: "150% 0px" });
      mo.observe(movie);
      var seenMovie = new IntersectionObserver(function (es) { if (es[es.length - 1].isIntersecting) { seenMovie.disconnect(); go(); } }, { threshold: 0.1 });
      seenMovie.observe(movie);
    } else go();
    /* The scheme toggle: drop the loaded set and load the other one. */
    if ("MutationObserver" in window) {
      var lastScheme = scheme();
      new MutationObserver(function () {
        var now = scheme();
        if (now === lastScheme) return;
        lastScheme = now;
        if (movieOn) { frames = []; shown = -1; movieStart(); }
      }).observe(document.body, { attributes: true, attributeFilter: ["data-md-color-scheme"] });
    }
  }

  /* Scroll handling reads no layout per frame: the page height and the movie's position are measured on load and resize
     (and when the page height changes), so a scroll event only reads window.scrollY and writes the progress bar and
     the movie frame. */
  var ticking = false, vh = 0, maxScroll = 0, movieTop = 0, movieH = 0;
  function measure() {
    vh = window.innerHeight;
    maxScroll = Math.max(root.scrollHeight - vh, 0);
    if (movie) {
      var r = movie.getBoundingClientRect();
      movieTop = r.top + window.scrollY;
      movieH = r.height;
    }
  }
  /* The frame to show: the wanted one if it has loaded, otherwise the nearest loaded one (a fast jump down the page
     must not leave a stale frame on screen). */
  function pick(k) {
    for (var d = 0; d < frames.length; d++) {
      var lo = k - d, hi = k + d;
      if (lo >= 0 && frames[lo].complete && frames[lo].naturalWidth) return lo;
      if (hi < frames.length && frames[hi].complete && frames[hi].naturalWidth) return hi;
    }
    return -1;
  }
  function update() {
    ticking = false;
    var y = window.scrollY;
    if (bar) bar.style.transform = "scaleX(" + (maxScroll > 0 ? clamp(y / maxScroll) : 0) + ")";
    if (movie && movieImg) {
      var mp = slider ? slider.value / slider.max : clamp((y - movieTop) / Math.max(movieH - vh, 1));
      movie.style.setProperty("--mf-mp", mp.toFixed(3));
      if (frames.length) {
        var k = pick(Math.min(frames.length - 1, Math.round(mp * (frames.length - 1))));
        if (k >= 0 && k !== shown) { movieImg.src = frames[k].src; shown = k; }
      }
    }
  }
  function onScroll() { if (!ticking) { ticking = true; window.requestAnimationFrame(update); } }
  if (!reduced) window.addEventListener("scroll", onScroll, { passive: true });
  function remeasure() { measure(); onScroll(); }
  window.addEventListener("resize", remeasure);
  window.addEventListener("load", remeasure);
  if ("ResizeObserver" in window) new ResizeObserver(remeasure).observe(root);
  measure();
  update();
})();
