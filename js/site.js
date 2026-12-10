/* Page behavior: header rule on scroll, active menu item, reveal on scroll, tabs, and GIFs that play only in view. */
(function () {
  "use strict";
  document.documentElement.classList.add("js");

  // header rule once the page scrolls
  var top = document.querySelector(".top");
  function onScroll() {
    if (top) { top.classList.toggle("scrolled", window.scrollY > 8); }
  }
  window.addEventListener("scroll", onScroll, { passive: true });
  onScroll();

  // active menu item: the last section whose top has passed a line below the header
  var links = Array.prototype.slice.call(document.querySelectorAll(".top nav a[href^='#']"));
  var targets = links.map(function (a) { return document.querySelector(a.getAttribute("href")); });
  function markActive() {
    var line = 120;
    var current = -1;
    for (var i = 0; i < targets.length; i++) {
      if (targets[i] && targets[i].getBoundingClientRect().top <= line) { current = i; }
    }
    for (var j = 0; j < links.length; j++) { links[j].classList.toggle("active", j === current); }
  }
  window.addEventListener("scroll", markActive, { passive: true });
  markActive();

  var reduced = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  var hasIO = "IntersectionObserver" in window;

  // reveal on scroll
  var reveals = document.querySelectorAll(".reveal");
  var showAll = /noreveal/.test(window.location.search);   // for still screenshots of the page
  if (hasIO && !reduced && !showAll) {
    var ro = new IntersectionObserver(function (entries) {
      entries.forEach(function (e) {
        if (e.isIntersecting) {
          e.target.classList.add("in");
          ro.unobserve(e.target);
        }
      });
    }, { rootMargin: "0px 0px -8% 0px", threshold: 0.08 });
    Array.prototype.forEach.call(reveals, function (el) { ro.observe(el); });
  } else {
    Array.prototype.forEach.call(reveals, function (el) { el.classList.add("in"); });
  }

  // GIFs: show a still frame until the figure is on screen, then play
  var gifs = document.querySelectorAll("img[data-gif]");
  function play(img) {
    if (img.getAttribute("src") !== img.dataset.gif) { img.setAttribute("src", img.dataset.gif); }
  }
  function still(img) {
    if (img.getAttribute("src") !== img.dataset.poster) { img.setAttribute("src", img.dataset.poster); }
  }
  Array.prototype.forEach.call(gifs, function (img) { img.dataset.poster = img.getAttribute("src"); });
  if (hasIO && !reduced) {
    var go = new IntersectionObserver(function (entries) {
      entries.forEach(function (e) {
        var img = e.target;
        if (img.closest("[hidden]")) { return; }
        if (e.isIntersecting) { play(img); } else { still(img); }
      });
    }, { threshold: 0.25 });
    Array.prototype.forEach.call(gifs, function (img) { go.observe(img); });
  }

  // tabs for the simulation movies
  Array.prototype.forEach.call(document.querySelectorAll("[role='tablist']"), function (list) {
    var tabs = Array.prototype.slice.call(list.querySelectorAll("[role='tab']"));
    function select(tab) {
      tabs.forEach(function (t) {
        var on = t === tab;
        t.setAttribute("aria-selected", on ? "true" : "false");
        t.tabIndex = on ? 0 : -1;
        var panel = document.getElementById(t.getAttribute("aria-controls"));
        if (!panel) { return; }
        panel.hidden = !on;
        var img = panel.querySelector("img[data-gif]");
        if (img) {
          if (on && !reduced) { play(img); } else { still(img); }
        }
      });
    }
    tabs.forEach(function (t, k) {
      t.addEventListener("click", function () { select(t); });
      t.addEventListener("keydown", function (ev) {
        var n = null;
        if (ev.key === "ArrowRight") { n = tabs[(k + 1) % tabs.length]; }
        if (ev.key === "ArrowLeft") { n = tabs[(k - 1 + tabs.length) % tabs.length]; }
        if (n) { ev.preventDefault(); n.focus(); select(n); }
      });
    });
  });
})();
