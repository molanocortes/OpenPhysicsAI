// films.js - the films page's script. Each film plays while it is on screen, from the frame its poster shows, unless
// the visitor asks for less motion or to save data; every film has a play and pause button, and a film paused by hand
// stays paused. The reel's scenes follow the reel and take it to a scene; a card's film opens large in a dialog. It
// makes no request of its own beyond the films the page names, and stores nothing.
(function () {
  "use strict";

  var reduce = window.matchMedia ? window.matchMedia("(prefers-reduced-motion: reduce)") : { matches: false };
  var saveData = !!(navigator.connection && navigator.connection.saveData);
  function autoplay() { return !reduce.matches && !saveData; }

  var films = Array.prototype.slice.call(document.querySelectorAll("video.sfilm"));
  var byHand = [];   // films the visitor paused: not started again by scrolling
  var onScreen = []; // films at least half on screen
  function has(list, v) { return list.indexOf(v) >= 0; }
  function drop(list, v) { var i = list.indexOf(v); if (i >= 0) list.splice(i, 1); }

  function toggleOf(video) { return video.parentNode.querySelector(".ftoggle"); }
  function show(video) {
    var b = toggleOf(video);
    if (!b) return;
    var playing = !video.paused;
    b.classList.toggle("is-playing", playing);
    var name = b.getAttribute("data-name") || "the film";
    b.setAttribute("aria-label", name === "the reel" ? (playing ? "Pause the reel" : "Play the reel")
                                                    : (playing ? "Pause: " : "Play: ") + name);
  }
  // a time to go to is kept until the film's length is known, since a browser ignores it before
  function seek(video, at) {
    if (video.readyState >= 1) video.currentTime = at;
    else video.setAttribute("data-seek", String(at));
  }
  // the first time a film plays it starts at its poster's frame, so the picture does not jump
  function start(video) {
    if (!video.getAttribute("data-begun")) {
      video.setAttribute("data-begun", "1");
      var at = parseFloat(video.getAttribute("data-start") || "0");
      if (at > 0) seek(video, at);
    }
    var p = video.play();
    if (p && p.catch) p.catch(function () { show(video); });
  }

  films.forEach(function (video) {
    video.addEventListener("loadedmetadata", function () {
      var at = video.getAttribute("data-seek");
      if (at !== null) { video.removeAttribute("data-seek"); video.currentTime = parseFloat(at); }
    });
    video.addEventListener("play", function () { show(video); });
    video.addEventListener("pause", function () { show(video); });
    var b = toggleOf(video);
    if (b) b.addEventListener("click", function () {
      if (video.paused) { drop(byHand, video); start(video); }
      else { if (!has(byHand, video)) byHand.push(video); video.pause(); }
    });
  });

  // 1. play while on screen; pause once mostly gone, or while the page is hidden
  if ("IntersectionObserver" in window) {
    var watch = new IntersectionObserver(function (entries) {
      entries.forEach(function (entry) {
        var video = entry.target;
        if (entry.isIntersecting && entry.intersectionRatio >= 0.5) {
          if (!has(onScreen, video)) onScreen.push(video);
          if (autoplay() && !has(byHand, video) && !document.hidden) start(video);
        } else if (entry.intersectionRatio < 0.2) {
          drop(onScreen, video);
          if (!video.paused) video.pause();
        }
      });
    }, { threshold: [0, 0.2, 0.5] });
    var begin = function () { films.forEach(function (v) { watch.observe(v); }); };
    // after the page has painted with its posters, so the films never compete with the first view
    if (document.readyState === "complete") begin(); else window.addEventListener("load", begin, { once: true });
  }
  document.addEventListener("visibilitychange", function () {
    films.forEach(function (v) {
      if (document.hidden) { if (!v.paused) v.pause(); }
      else if (autoplay() && has(onScreen, v) && !has(byHand, v)) start(v);
    });
  });
  if (reduce.addEventListener) reduce.addEventListener("change", function () {
    if (reduce.matches) films.forEach(function (v) { if (!v.paused) v.pause(); });
  });

  // 2. the reel: the scene playing is marked, and each scene's button plays the reel from there
  var reel = document.querySelector("video.reel-film");
  var chips = Array.prototype.slice.call(document.querySelectorAll(".chip"));
  if (reel && chips.length) {
    var starts = chips.map(function (c) { return parseFloat(c.getAttribute("data-t") || "0"); });
    var row = chips[0].parentNode, shown = -1;
    var mark = function () {
      var t = reel.currentTime, k = 0;
      for (var i = 0; i < starts.length; i++) if (t >= starts[i] + 0.2) k = i;  // a scene counts once half faded in
      chips.forEach(function (c, i) {
        if (i === k) c.setAttribute("aria-current", "true"); else c.removeAttribute("aria-current");
      });
      // on a narrow screen the row scrolls sideways: keep the scene playing in view (the row only, never the page)
      if (k !== shown && row.scrollWidth > row.clientWidth) {
        var c = chips[k], left = c.offsetLeft, right = left + c.offsetWidth; // the row is the offset parent
        if (left < row.scrollLeft || right > row.scrollLeft + row.clientWidth) {
          row.scrollTo({ left: Math.max(0, left - 24), behavior: reduce.matches ? "auto" : "smooth" });
        }
      }
      shown = k;
    };
    reel.addEventListener("timeupdate", mark);
    reel.addEventListener("seeked", mark);
    mark();
    chips.forEach(function (chip, i) {
      chip.addEventListener("click", function () {
        reel.setAttribute("data-begun", "1");
        seek(reel, i === 0 ? 0 : starts[i] + 0.45); // past the crossfade
        drop(byHand, reel);
        start(reel);
        chips.forEach(function (c) { if (c === chip) c.setAttribute("aria-current", "true"); else c.removeAttribute("aria-current"); });
      });
    });
    reel.addEventListener("click", function () {
      if (reel.paused) { drop(byHand, reel); start(reel); } else { if (!has(byHand, reel)) byHand.push(reel); reel.pause(); }
    });
  }

  // 3. a film watched large: the same film with the browser's own controls, and the card's words with the details
  var dialog = document.getElementById("viewer");
  if (dialog && typeof dialog.showModal === "function") {
    var big = dialog.querySelector("video");
    var words = dialog.querySelector(".viewer-text");
    var opener = null, resume = null, bigFrom = 0;
    big.addEventListener("loadedmetadata", function () { if (bigFrom > 0 && big.currentTime < 0.05) big.currentTime = bigFrom; });
    var open = function (card) {
      var small = card.querySelector("video.sfilm");
      var poster = card.querySelector("img.poster");
      opener = document.activeElement;
      resume = small && !small.paused ? small : null;
      if (resume) resume.pause();
      while (words.firstChild) words.removeChild(words.firstChild);
      var text = card.querySelector(".ftext").cloneNode(true);
      var title = text.querySelector("h3");
      if (title) title.id = "viewer-title";
      words.appendChild(text);
      var detail = card.querySelector(".fdetail");
      if (detail) { detail = detail.cloneNode(true); detail.hidden = false; words.appendChild(detail); }
      big.setAttribute("aria-label", poster ? poster.alt : "");
      big.width = small.width; big.height = small.height;
      big.poster = poster ? poster.currentSrc || poster.src : "";
      bigFrom = parseFloat(small.getAttribute("data-start") || "0");
      big.src = small.querySelector("source").src;
      dialog.showModal();
      if (autoplay()) { var p = big.play(); if (p && p.catch) p.catch(function () {}); }
    };
    dialog.addEventListener("close", function () {
      bigFrom = 0;
      big.pause();
      big.removeAttribute("src");
      big.load();
      if (resume && autoplay() && has(onScreen, resume)) start(resume);
      if (opener && opener.focus) opener.focus();
    });
    dialog.addEventListener("click", function (event) { if (event.target === dialog) dialog.close(); }); // the backdrop
    dialog.querySelector(".viewer-close").addEventListener("click", function () { dialog.close(); });
    Array.prototype.forEach.call(document.querySelectorAll(".fcard"), function (card) {
      var expand = card.querySelector(".fexpand");
      if (expand) expand.addEventListener("click", function () { open(card); });
      var video = card.querySelector("video.sfilm");
      if (video) video.addEventListener("click", function () { open(card); });
    });
  } else {
    // without dialogs, the expand buttons have nothing to open
    Array.prototype.forEach.call(document.querySelectorAll(".fexpand"), function (b) { b.hidden = true; });
  }
})();
