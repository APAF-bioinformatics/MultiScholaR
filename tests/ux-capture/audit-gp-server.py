# Audit double of the g:Profiler address: answers by the word in the mode file.
import http.server, json, sys, time
mode_file, log = sys.argv[1], sys.argv[2]
class H(http.server.BaseHTTPRequestHandler):
    def do_POST(self):
        self.rfile.read(int(self.headers.get("Content-Length") or 0))
        mode = open(mode_file).read().strip(); version = "data_versions" in self.path
        code, body = 200, {"message": "The service is being maintained"}
        if not version: H.lists = getattr(H, "lists", 0) + 1 if mode == getattr(H, "was", "") else 1; H.was = mode
        if mode == "503" or (mode == "gost503" and not version) or (mode == "second" and not version and H.lists > 1): code = 503
        elif not version and mode == "null": body = {"result": None, "meta": {}}
        elif not version and mode == "second": body = {"result": [], "meta": {}}
        elif version and mode != "both": body = {"gprofiler_version": "e113_eg59_p19_f6a03c19", "biomart": "Ensembl", "biomart_version": "113"}
        elif not version and mode == "empty": body = {"result": [], "meta": {"genes_metadata": {}}}
        open(log, "a").write("%s %s %s %d\n" % (time.strftime("%H:%M:%S"), mode, self.path, code))
        data = json.dumps(body).encode(); self.send_response(code); self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(data))); self.send_header("Connection", "close"); self.end_headers(); self.wfile.write(data)
    def log_message(self, *a): pass
http.server.ThreadingHTTPServer(("127.0.0.1", 80), H).serve_forever()
