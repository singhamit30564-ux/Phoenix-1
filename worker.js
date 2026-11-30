/* A disposable worker keeps analysis off the UI thread; terminate to cancel. */
importScripts('analysis.js', 'advanced.js');
self.onmessage = ({data}) => {
  try { self.postMessage({ok: true, result: Phylo.runTask(data)}); }
  catch (error) { self.postMessage({ok: false, error: error.message || 'Analysis failed.'}); }
};
