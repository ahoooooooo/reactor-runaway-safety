// Dash 以文字為 key 替換 .tex。把清理與排版排成同一佇列，避免快速切頁時互相覆蓋。
(function () {
  "use strict";
  const removed = new Set();
  let queued = false;

  function schedule() {
    if (queued) return;
    queued = true;
    requestAnimationFrame(flush);
  }

  function flush() {
    queued = false;
    const mj = window.MathJax;
    if (!mj?.startup?.promise || !mj.typesetPromise || !mj.typesetClear) return;
    mj.startup.promise = mj.startup.promise.then(async () => {
      const stale = Array.from(removed).filter(node => !node.isConnected);
      removed.clear();
      if (stale.length) mj.typesetClear(stale);

      const nodes = Array.from(document.querySelectorAll(".tex:not([data-tex-done])"));
      if (!nodes.length) return;
      await mj.typesetPromise(nodes);
      nodes.forEach(node => node.setAttribute("data-tex-done", ""));
    }).catch(err => console.error("MathJax 排版失敗", err));
  }

  function hasMath(node) {
    return node.nodeType === Node.ELEMENT_NODE &&
      (node.matches(".tex") || node.querySelector(".tex"));
  }

  function start() {
    new MutationObserver(records => {
      let changed = false;
      for (const record of records) {
        for (const node of record.removedNodes) {
          if (hasMath(node)) removed.add(node);
        }
        if (!changed) changed = Array.from(record.addedNodes).some(hasMath);
      }
      if (removed.size || changed) schedule();
    }).observe(document.body, {childList: true, subtree: true});
    schedule();
    window.addEventListener("load", schedule, {once: true});
  }

  if (document.body) start();
  else document.addEventListener("DOMContentLoaded", start, {once: true});
})();
