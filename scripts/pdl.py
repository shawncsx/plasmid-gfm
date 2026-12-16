"""Parallel ranged HTTP downloader with resume (stdlib only).
usage: python pdl.py <url> <out> [--conns 8] [--chunk-mb 16] [--md5 <hex>] [--timeout 120]
"""
import argparse, hashlib, os, subprocess, sys, tempfile, threading, time
from concurrent.futures import ThreadPoolExecutor

def head(url, timeout):
    for attempt in range(6):
        try:
            hf = tempfile.NamedTemporaryFile(delete=False); hf.close()
            p = subprocess.run(["curl", "-sS", "-L", "--max-time", str(min(timeout, 60)), "-r", "0-0",
                                "-D", hf.name, "-o", os.devnull, url],
                               capture_output=True, timeout=min(timeout, 60) + 10)
            hdrs = open(hf.name, errors="ignore").read(); os.unlink(hf.name)
            if p.returncode != 0:
                raise RuntimeError(p.stderr.decode("utf-8", "ignore")[:200])
            for line in hdrs.splitlines():
                if line.lower().startswith("content-range:") and "/" in line:
                    return int(line.rsplit("/", 1)[1].strip())
            raise RuntimeError("no content-range")
        except Exception as e:
            print("head error", e, flush=True)
            time.sleep(2 + attempt * 2)
    raise SystemExit("cannot determine size")

def download_part(url, outdir, idx, start, end, timeout, tries=6):
    path = os.path.join(outdir, f"{idx:05d}.part")
    want = end - start + 1
    if os.path.exists(path) and os.path.getsize(path) == want:
        return want
    for t in range(tries):
        try:
            pos = os.path.getsize(path) if os.path.exists(path) else 0
            if pos > want:
                os.remove(path); pos = 0
            if pos == want:
                return want
            tmp = path + ".cur"
            if os.path.exists(tmp): os.remove(tmp)
            p = subprocess.run(["curl", "-sS", "-L", "--max-time", str(max(timeout, 600)), "-r",
                                f"{start + pos}-{end}", "-o", tmp, url],
                               capture_output=True, timeout=max(timeout, 600) + 10)
            if p.returncode != 0:
                raise RuntimeError(p.stderr.decode("utf-8", "ignore")[:200])
            with open(tmp, "rb") as f, open(path, "ab") as o:
                while True:
                    b = f.read(1 << 20)
                    if not b: break
                    o.write(b)
            os.remove(tmp)
            if os.path.getsize(path) == want:
                return want
            raise RuntimeError(f"short part {os.path.getsize(path)}/{want}")
        except Exception as e:
            print(f"  part {idx} retry {t}: {e}", flush=True)
            time.sleep(2 + 3 * t)
    raise RuntimeError(f"part {idx} failed")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("url"); ap.add_argument("out")
    ap.add_argument("--conns", type=int, default=8)
    ap.add_argument("--chunk-mb", type=int, default=16)
    ap.add_argument("--md5", default="")
    ap.add_argument("--timeout", type=int, default=180)
    a = ap.parse_args()
    # direct file download if no range support / small
    total = head(a.url, a.timeout)
    print("total", total, flush=True)
    partdir = a.out + ".parts"
    os.makedirs(partdir, exist_ok=True)
    chunk = a.chunk_mb * 1024 * 1024
    ranges = []
    for i, s in enumerate(range(0, total, chunk)):
        e = min(total - 1, s + chunk - 1)
        ranges.append((i, s, e))
    print("parts", len(ranges), "conns", a.conns, flush=True)
    t0 = time.time(); done = [0]; lock = threading.Lock()
    def work(r):
        n = download_part(a.url, partdir, *r, a.timeout)
        with lock:
            done[0] += n
            if done[0] % (50 * 1024 * 1024) < n or done[0] == total:
                dt = time.time() - t0
                print(f"  {done[0]/1e6:.1f}/{total/1e6:.1f} MB {done[0]/dt/1e6:.2f} MB/s", flush=True)
        return n
    with ThreadPoolExecutor(max_workers=a.conns) as ex:
        list(ex.map(work, ranges))
    h = hashlib.md5() if a.md5 else None
    with open(a.out, "wb") as o:
        for i, _, _ in ranges:
            p = os.path.join(partdir, f"{i:05d}.part")
            with open(p, "rb") as f:
                while True:
                    b = f.read(1 << 20)
                    if not b: break
                    o.write(b)
                    if h: h.update(b)
    if h:
        got = h.hexdigest()
        print("md5", got, "expected", a.md5, "OK" if got.lower() == a.md5.lower() else "MISMATCH", flush=True)
        if got.lower() != a.md5.lower(): raise SystemExit(2)
    print("DONE", a.out, os.path.getsize(a.out), "%.1fs" % (time.time() - t0), flush=True)

if __name__ == "__main__":
    main()