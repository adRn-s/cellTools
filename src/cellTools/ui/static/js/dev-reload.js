// cellStudio --dev only: reload the page when a static file changes or the dev server restarts.
(() => {
  let lost = false;
  const es = new EventSource("api/dev/events");
  es.onmessage = (e) => {
    const m = JSON.parse(e.data);
    if (m.type === "reload" || (m.type === "hello" && lost)) location.reload();
  };
  es.onerror = () => { lost = true; };  // EventSource reconnects by itself; "hello" then reloads
})();
