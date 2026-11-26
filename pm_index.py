#!/usr/bin/env python3
"""pm_index: line index for phase identification (search-match) (SQLite).

  python pm_index.py build  --db index.sqlite --csd [--csd-python PATH] [--workers N] [--limit N]
  python pm_index.py build  --db index.sqlite --cif-dir FOLDER [--source NAME]
  python pm_index.py cod-sync [--cod-dir FOLDER] [--archive]  (local copy of the COD, then updates)
  python pm_index.py build  --db index.sqlite --cod [--cod-dir FOLDER]
  python pm_index.py stats  --db index.sqlite
  python pm_index.py info   --db index.sqlite IDENTIFIER
  python pm_index.py view   --db index.sqlite IDENTIFIER       (opens the structure in Mercury)
  python pm_index.py bench  [--limit 300]                      (times the reading of the CSD, writes nothing)

"build" is incremental: only entries missing from the index are calculated. It can be
interrupted (Ctrl-C) and run again; run after a CSD update, it only adds the new refcodes.
The index does not contain the structures, only the strongest lines and a summary record;
the structure is read again from its source when needed.
"""
import argparse, base64, glob, json, os, queue, re, shutil, sqlite3, subprocess, sys, tempfile, threading, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")      # parallel calculations by processes, not threads

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
if os.name == "nt":
    # conda-type Python run directly (without "activation"): the numpy numerical DLLs (BLAS/LAPACK)
    # are in <python>\Library\bin, which is then not on the PATH -> crash 0xc06d007f in numpy.linalg.
    _pre = os.path.dirname(os.path.abspath(sys.executable))
    _dirs = [d for d in (os.path.join(_pre, "Library", "mingw-w64", "bin"), os.path.join(_pre, "Library", "usr", "bin"),
                         os.path.join(_pre, "Library", "bin"), os.path.join(_pre, "Scripts"), _pre) if os.path.isdir(d)]
    _path = os.environ.get("PATH", "").split(os.pathsep)
    os.environ["PATH"] = os.pathsep.join(_dirs + [d for d in _path if d not in _dirs])
    for _d in _dirs:
        try:
            os.add_dll_directory(_d)
        except (AttributeError, OSError):
            pass
import faulthandler
faulthandler.enable()      # on a hard crash (also in worker processes), show where
import numpy as np
import pm_core as pc

SCHEMA = """
CREATE TABLE IF NOT EXISTS entries (
  id INTEGER PRIMARY KEY, source TEXT NOT NULL, ident TEXT NOT NULL, status TEXT NOT NULL,
  stamp TEXT, name TEXT, formula TEXT, elements TEXT, sg TEXT,
  a REAL, b REAL, c REAL, al REAL, be REAL, ga REAL, vol REAL, temp_K REAL,
  nlines INTEGER, lines BLOB, info TEXT, added TEXT,
  UNIQUE(source, ident));
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
"""
COLS = ("source", "ident", "status", "stamp", "name", "formula", "elements", "sg", "a", "b", "c", "al", "be", "ga",
        "vol", "temp_K", "nlines", "lines", "info", "added")


def _writable(path):
    d = os.path.dirname(os.path.abspath(path)) or "."
    return os.access(d, os.W_OK) and (not os.path.exists(path) or os.access(path, os.W_OK))


def open_db(path):
    """Open the index. A shared read-only index (e.g. C:\\ProgramData\\GSASII) is opened without writing to it."""
    if os.path.exists(path) and not _writable(path):
        import pathlib
        return sqlite3.connect(pathlib.Path(os.path.abspath(path)).as_uri() + "?mode=ro", uri=True)
    con = sqlite3.connect(path)
    con.executescript(SCHEMA)
    return con


def record_from_structure(source, ident, st, info=None, stamp=""):
    """Compute the index record of a structure (dict ready to insert)."""
    meta = dict(st.get("meta") or {})
    meta.update(info or {})
    rec = {"source": source, "ident": ident, "stamp": stamp, "status": "ok", "name": meta.get("name", ""),
           "formula": meta.get("formula", ""), "sg": meta.get("sg", ""), "temp_K": meta.get("temp_K"),
           "elements": "", "vol": None, "nlines": 0, "lines": None}
    cell = st.get("cell")
    if cell and all(v is not None for v in cell):
        rec.update(dict(zip(("a", "b", "c", "al", "be", "ga"), cell)))
        try:
            rec["vol"] = pc.cell_volume(cell)
        except Exception:
            pass
    try:
        if not st.get("atoms"):
            raise ValueError("nocoords")
        rec["elements"] = " " + " ".join(pc.elements_of(st)) + " "
        if not rec["formula"]:
            rec["formula"] = pc.formula_from_atoms(st)
        b, inten, hkl, dmin_eff = pc.stored_lines(st)
        rec["lines"] = pc.pack_lines(b, inten, hkl)
        rec["nlines"] = int(len(b))
        if dmin_eff > pc.D_MIN_STORE + 1e-6:
            meta["dmin_calc"] = round(dmin_eff, 3)
        if meta.get("nosym"):
            raise ValueError("undetermined symmetry (no usable operators or symbol)")
        if meta.get("sym_from"):
            meta["warning"] = "; ".join(x for x in (meta.get("warning"), "symmetry derived from the %s" % meta.pop("sym_from")) if x)
    except ValueError as e:
        rec["status"] = "nocoords" if str(e) in ("nocoords", "no atomic coordinates", "pas de coordonnées atomiques") else "error: %s" % e
        if ("symmetry" in str(e) or "symétrie" in str(e)) and not pc.have_gemmi():
            rec["stamp"] = ""           # will be retried once the gemmi module is installed
    except Exception as e:  # unusable entry: recorded so that it is not retried at each update
        rec["status"] = "error: %s: %s" % (type(e).__name__, e)
    meta.pop("nosym", None)
    rec["info"] = json.dumps(meta, ensure_ascii=False)
    return rec


def insert(con, recs):
    now = time.strftime("%Y-%m-%d")
    rows = []
    for r in recs:
        r = dict(r)
        r["added"] = now
        if isinstance(r.get("lines"), str):
            r["lines"] = base64.b64decode(r["lines"])
        rows.append(tuple(r.get(c) for c in COLS))
    con.executemany("INSERT OR REPLACE INTO entries (%s) VALUES (%s)" % (",".join(COLS), ",".join("?" * len(COLS))), rows)
    con.commit()


def known(con, source):
    return {i: s for i, s in con.execute("SELECT ident, stamp FROM entries WHERE source=?", (source,))}


# ---- source: CIF folder --------------------------------------------------------------------
def _cif_job(args):
    source, root, rel, stamp = args
    try:
        with open(os.path.join(root, rel), "r", errors="replace") as f:
            st = pc.structure_from_cif(f.read())
    except Exception as e:
        return {"source": source, "ident": rel, "stamp": stamp, "status": "error: %s" % e, "info": "{}"}
    rec = record_from_structure(source, rel, st, stamp=stamp)
    if not rec["name"]:
        rec["name"] = os.path.splitext(os.path.basename(rel))[0]
    return rec


def build_cif_dir(con, root, source, workers, limit=None):
    root = os.path.abspath(root)
    files = sorted(glob.glob(os.path.join(root, "**", "*.cif"), recursive=True))
    have = known(con, source)
    todo = []
    for p in files:
        rel = os.path.relpath(p, root)
        s = os.stat(p)
        stamp = "%d:%d" % (s.st_size, int(s.st_mtime))
        if have.get(rel) != stamp:
            todo.append((source, root, rel, stamp))
    if limit:
        todo = todo[:limit]
    present = {os.path.relpath(p, root) for p in files}
    gone = [i for i in have if i not in present]
    print("[%s] %d CIF files, %d already in the index, %d to process%s" % (source, len(files), len(files) - len(todo), len(todo),
          ", %d removed (files deleted from the folder)" % len(gone) if gone and files else ""))
    if gone and files:      # a CIF deleted from the folder is also removed from the index (not if the folder is empty/missing)
        con.executemany("DELETE FROM entries WHERE source=? AND ident=?", [(source, i) for i in gone])
    con.execute("INSERT OR REPLACE INTO meta VALUES (?,?)", ("root:" + source, root))
    con.commit()
    if not todo:
        return 0
    t0 = time.time()
    done = 0
    batch = []
    if workers > 1 and len(todo) > 50:
        import multiprocessing as mp
        pool = mp.Pool(workers)
        it = pool.imap_unordered(_cif_job, todo, chunksize=20)
    else:
        pool, it = None, map(_cif_job, todo)
    try:
        for rec in it:
            batch.append(rec)
            done += 1
            if len(batch) >= 500:
                insert(con, batch)
                batch = []
                print("   %d/%d  (%.0f/s)" % (done, len(todo), done / (time.time() - t0)), flush=True)
    finally:
        insert(con, batch)
        if pool:
            pool.terminate()
    print("[%s] %d entries added in %.1f s" % (source, done, time.time() - t0))
    return done


# ---- source: COD (local copy of the CIF collection) ----------------------------------------
COD_RSYNC = "rsync://www.crystallography.net/cif/"
COD_ARCHIVE = "http://www.crystallography.net/archives/cod-cifs-mysql.tgz"
COD_DEFAULT_DIR = os.path.join(os.path.expanduser("~"), "COD", "cif")
COD_MARK = ".pm_cod_mirror"
_COD_ID = re.compile(r"^(\d{7})\.cif$")


def _clean_txt(v):
    if v is None:
        return ""
    v = " ".join(str(v).split())
    return "" if v in ("?", ".") else v


def cod_dir(con, hint=None):
    """Folder of the local copy: --cod-dir, otherwise the one recorded in the index, otherwise ~/COD/cif."""
    if hint:
        return os.path.abspath(os.path.expanduser(hint))
    r = con.execute("SELECT value FROM meta WHERE key='root:COD'").fetchone() if con is not None else None
    return r[0] if r else COD_DEFAULT_DIR


def cod_info(st):
    """Summary record and possible exclusion reason of a COD entry. -> (info, name, exclusion|None)"""
    tg = st.get("tags") or {}
    g = lambda k: _clean_txt(tg.get(k))
    names = [x for x in (g("_chemical_name_mineral"), g("_chemical_name_common"), g("_chemical_name_systematic")) if x]
    info = {"synonyms": names[1:], "authors": "; ".join(_clean_txt(a) for a in (st.get("authors") or [])[:12]),
            "journal": g("_journal_name_full"), "volume": g("_journal_volume"), "page": g("_journal_page_first"),
            "year": pc._num(tg.get("_journal_year")), "doi": g("_journal_paper_doi"),
            "z": (lambda z: int(z) if z is not None and float(z).is_integer() else z)(pc._num(tg.get("_cell_formula_units_z"))), "density": pc._num(tg.get("_exptl_crystal_density_diffrn")),
            "color": g("_exptl_crystal_colour"), "remarks": g("_publ_section_title")[:300]}
    r = pc._num(tg.get("_refine_ls_r_factor_gt") or tg.get("_refine_ls_r_factor_all"))
    if r is not None:
        info["rfac"] = round(100 * r, 2) if r < 1 else r
    p = pc._num(tg.get("_diffrn_ambient_pressure"))
    if p is not None and abs(p - 101.3) > 5:
        info["pressure"] = "%g kPa" % p
    method = g("_cod_struct_determination_method").lower()
    flag = g("_cod_error_flag").lower()
    dup = g("_cod_duplicate_entry")
    warn = []
    if flag == "warnings":
        warn.append("entry flagged \"warnings\" by the COD")
    if g("_cod_related_optimal_struct"):
        warn.append("the COD points to a better determination: %s" % g("_cod_related_optimal_struct"))
    if "powder" in method:
        warn.append("structure determined from powder data")
    if warn:
        info["warning"] = " ; ".join(warn)
    info = {k: v for k, v in info.items() if v not in (None, "", [])}
    excl = None
    if flag in ("errors", "retracted"):
        excl = flag
    elif "theor" in method or "predict" in method:
        excl = "theoretical"
    elif dup:
        excl = "duplicate of %s" % dup
    return info, (names[0] if names else ""), excl


def _cod_job(args):
    root, rel, stamp = args
    ident = os.path.splitext(os.path.basename(rel))[0]
    base = {"source": "COD", "ident": ident, "stamp": stamp}
    try:
        with open(os.path.join(root, rel), "r", errors="replace") as f:
            st = pc.structure_from_cif(f.read())
    except Exception as e:
        return dict(base, status="error: %s" % e, info=json.dumps({"relpath": rel}))
    info, name, excl = cod_info(st)
    info["relpath"] = rel
    if excl:        # excluded: the record is kept, the lines are not calculated
        meta = dict(st.get("meta") or {})
        rec = dict(base, status="excluded: " + excl, name=name or meta.get("name", ""), formula=meta.get("formula", ""),
                   sg=meta.get("sg", ""), temp_K=meta.get("temp_K"), elements="", nlines=0, lines=None)
        cell = st.get("cell")
        if cell and all(v is not None for v in cell):
            rec.update(dict(zip(("a", "b", "c", "al", "be", "ga"), cell)))
        rec["info"] = json.dumps(info, ensure_ascii=False)
        return rec
    rec = record_from_structure("COD", ident, st, info=info, stamp=stamp)
    if name:
        rec["name"] = name
    rec["name"] = _clean_txt(rec.get("name"))
    return rec


def scan_cod(root):
    """Walk the local copy. -> {identifier: (relative path, size:date)}"""
    out = {}
    stack = [root]
    while stack:
        d = stack.pop()
        try:
            it = list(os.scandir(d))
        except OSError:
            continue
        for e in it:
            if e.is_dir(follow_symlinks=False):
                if not e.name.startswith("."):
                    stack.append(e.path)
            else:
                m = _COD_ID.match(e.name)
                if m:
                    s = e.stat()
                    out[m.group(1)] = (os.path.relpath(e.path, root), "%d:%d" % (s.st_size, int(s.st_mtime)))
    return out


def _eta(sec):
    return "%.0f min" % (sec / 60) if sec < 5400 else "%.1f h" % (sec / 3600) if sec < 172800 else "%.1f days" % (sec / 86400)


def build_cod(con, root, workers, limit=None, rebuild=False):
    root = cod_dir(con, root)
    if not os.path.isdir(root):
        sys.exit("local copy of the COD not found (%s): run \"pm_index.py cod-sync\" first" % root)
    if not pc.have_gemmi():
        print("[COD] warning: gemmi module missing. Files without symmetry operators (a few percent)\n"
              "      will be skipped; install it with:  %s -m pip install gemmi  and run again." % sys.executable, flush=True)
    print("[COD] scanning %s…" % root, flush=True)
    files = scan_cod(root)
    if not files:
        sys.exit("no COD CIF file (7 digits .cif) in %s" % root)
    have = {} if rebuild else known(con, "COD")
    todo = [(root, rel, stamp) for ident, (rel, stamp) in sorted(files.items()) if have.get(ident) != stamp]
    nmiss = len(todo)
    if limit:
        todo = todo[::max(1, len(todo) // limit)][:limit]
    gone = [i for i in known(con, "COD") if i not in files]
    print("[COD] %d files, %d already in the index, %d to process%s" % (
        len(files), len(files) - nmiss, len(todo), ", %d removed from the COD" % len(gone) if gone else ""))
    con.execute("INSERT OR REPLACE INTO meta VALUES (?,?)", ("root:COD", root))
    if gone and len(gone) < 0.2 * len(files):     # entries deleted upstream (not an incomplete folder)
        con.executemany("DELETE FROM entries WHERE source='COD' AND ident=?", [(i,) for i in gone])
    con.commit()
    if not todo:
        return 0
    import random
    random.Random(0).shuffle(todo)     # shuffled order: the displayed speed is representative from the start
    workers = workers if len(todo) > 50 else 1
    print("[COD] %d parallel processes (%d cores); progress shown every 30 s"
          % (workers, os.cpu_count() or 1), flush=True)
    done, batch = 0, []
    if workers > 1 and len(todo) > 50:
        import multiprocessing as mp
        pool = mp.Pool(workers)
        it = pool.imap_unordered(_cod_job, todo, chunksize=40)
    else:
        pool, it = None, map(_cod_job, todo)
    t0 = last = time.time()
    seen = set()
    try:
        for rec in it:
            batch.append(rec)
            done += 1
            if len(batch) >= 1000 or time.time() - last > 30:
                insert(con, batch)
                batch = []
                last = time.time()
                rate = done / (last - t0)
                msg = ""
                if pool:
                    seen.update(w.pid for w in pool._pool)
                    if len(seen) > workers:
                        msg = "   WARNING: %d worker processes crashed and were restarted" % (len(seen) - workers)
                print("   %d/%d  (%.1f/s, ~%s left)%s" % (done, len(todo), rate, _eta((len(todo) - done) / rate), msg), flush=True)
    except KeyboardInterrupt:
        print("\ninterrupted: the work done is kept, run the same command again to continue")
    finally:
        insert(con, batch)
        if pool:
            pool.terminate()
    dt = time.time() - t0
    print("[COD] %d entries processed in %.1f min (%.0f per second)" % (done, dt / 60, done / max(dt, 1e-9)))
    return done


def _mirror_ok(dest):
    """Can the folder receive the copy? (rsync --delete erases what is not in the COD)"""
    if not os.path.isdir(dest):
        return True
    names = [n for n in os.listdir(dest) if not n.startswith(".")]
    if os.path.exists(os.path.join(dest, COD_MARK)) or not names:
        return True
    return all(re.match(r"^\d$", n) for n in names)        # already a COD tree (1 … 9)


def cod_sync(dest, archive=False, url=None):
    """Create or update the local copy of the COD CIF files (rsync; --archive: HTTP archive)."""
    dest = os.path.abspath(os.path.expanduser(dest))
    if not _mirror_ok(dest):
        sys.exit("%s contains something other than the COD: choose an empty or dedicated folder (--cod-dir)" % dest)
    os.makedirs(dest, exist_ok=True)
    with open(os.path.join(dest, COD_MARK), "w") as f:
        f.write("local copy of the COD, maintained by pm_index.py cod-sync\n")
    free = shutil.disk_usage(dest).free / 1e9
    print("[COD] folder: %s   (free space: %.0f GB)" % (dest, free), flush=True)
    if archive:
        return _cod_sync_archive(dest, url or COD_ARCHIVE)
    rs = shutil.which("rsync")
    if not rs:
        sys.exit("rsync not found: run again with --archive")
    cmd = [rs, "-a", "-v", "--delete", "--exclude", COD_MARK, COD_RSYNC, dest + os.sep]
    print("[COD] " + " ".join(cmd), flush=True)
    print("[COD] first copy: long (the whole collection); later ones only fetch what is new.", flush=True)
    t0, n, last = time.time(), 0, time.time()
    try:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
        tail = []
        for ln in p.stdout:
            ln = ln.rstrip()
            if ln.endswith(".cif"):
                n += 1
                if time.time() - last > 10:
                    last = time.time()
                    print("   %d files received (%.0f min) … %s" % (n, (time.time() - t0) / 60, ln[-24:]), flush=True)
            elif ln:
                tail = (tail + [ln])[-8:]
        rc = p.wait()
    except KeyboardInterrupt:
        p.terminate()
        print("\ninterrupted: run the same command again to resume where the copy stopped")
        return 1
    if rc != 0:
        print("\n".join(tail))
        print("[COD] rsync failed (code %d). If port 873 is blocked by the network, try:\n"
              "      pm_index.py cod-sync --archive   (HTTP archive, updated by the COD every 3-4 months)" % rc)
        return rc
    print("[COD] copy up to date: %d files received or changed in %.1f min" % (n, (time.time() - t0) / 60))
    return 0


def _download_resume(url, path):
    """Download url to path, resuming where a cut occurred (HTTP Range requests)."""
    import urllib.request, urllib.error
    total, fails, last, t0 = None, 0, time.time(), time.time()
    while True:
        have = os.path.getsize(path) if os.path.exists(path) else 0
        if total is not None and have >= total:
            return True
        req = urllib.request.Request(url, headers={"User-Agent": "pm_index (GSAS-II user script)"})
        if have:
            req.add_header("Range", "bytes=%d-" % have)
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                if have and resp.status != 206:           # the server ignores resuming: start again from zero
                    have = 0
                rng = resp.headers.get("Content-Range")   # bytes a-b/total
                if rng and "/" in rng and rng.split("/")[-1].isdigit():
                    total = int(rng.split("/")[-1])
                elif resp.headers.get("Content-Length"):
                    total = have + int(resp.headers["Content-Length"])
                with open(path, "ab" if have else "wb") as f:
                    while True:
                        buf = resp.read(1 << 20)
                        if not buf:
                            break
                        f.write(buf)
                        fails = 0
                        if time.time() - last > 10:
                            last = time.time()
                            done = f.tell()
                            print("   %.2f GB%s  (%.0f min)" % (done / 1e9, " of %.2f (%.0f %%)" % (total / 1e9, 100.0 * done / total)
                                                              if total else "", (time.time() - t0) / 60), flush=True)
        except urllib.error.HTTPError as e:
            if e.code == 416:                             # range beyond the file: everything is already there
                return True
            fails += 1
        except KeyboardInterrupt:
            print("\ninterrupted: run the same command again to resume the download")
            return False
        except Exception as e:
            fails += 1
            print("   connection cut (%s): resuming…" % str(e)[:60], flush=True)
        if total is None and fails == 0:                  # unknown size and normal end of stream
            return True
        if fails >= 30:
            print("[COD] too many successive cuts: run the same command later (the download will resume)")
            return False
        if fails:
            time.sleep(min(60, 3 * fails))


def _cod_sync_archive(dest, url, keep=False):
    """Download the COD archive (with resume) next to the folder, then extract the CIF files."""
    import tarfile
    if url == COD_ARCHIVE:
        try:
            import lzma  # noqa: F401
            url = COD_ARCHIVE[:-4] + ".txz"               # same content, much more compact
        except ImportError:
            pass
    arch = os.path.join(os.path.dirname(dest.rstrip(os.sep)) or dest, os.path.basename(url) + ".part")
    print("[COD] downloading %s\n      to %s (automatic resume after a cut)" % (url, arch), flush=True)
    if not _download_resume(url, arch):
        return 1
    print("[COD] download finished (%.2f GB); extracting the CIF files…" % (os.path.getsize(arch) / 1e9), flush=True)
    t0, n, nskip, last = time.time(), 0, 0, time.time()
    part = re.compile(r"^[0-9A-Za-z_.-]+$")
    try:
        with tarfile.open(arch, mode="r|*") as tar:
            for m in tar:
                if not m.isfile() or not _COD_ID.match(os.path.basename(m.name)):
                    continue
                parts = m.name.replace("\\", "/").split("/")
                if "cif" in parts[:-1]:
                    parts = parts[len(parts) - parts[::-1].index("cif"):]
                else:
                    parts = parts[-4:]
                if any(not part.match(x) or x in (".", "..") for x in parts):
                    continue
                path = os.path.join(dest, *parts)
                try:
                    st = os.stat(path)
                    if st.st_size == m.size and int(st.st_mtime) == int(m.mtime):
                        nskip += 1
                        continue
                except OSError:
                    pass
                os.makedirs(os.path.dirname(path), exist_ok=True)
                src = tar.extractfile(m)
                with open(path, "wb") as f:
                    shutil.copyfileobj(src, f)
                if m.mtime:
                    os.utime(path, (m.mtime, m.mtime))
                n += 1
                if time.time() - last > 10:
                    last = time.time()
                    print("   %d files extracted (%.0f min)" % (n + nskip, (time.time() - t0) / 60), flush=True)
    except (tarfile.ReadError, EOFError, OSError) as e:
        print("[COD] unreadable or incomplete archive (%s): delete %s and run again" % (e, arch))
        return 1
    print("[COD] %d CIF files extracted (%d already present) in %.1f min" % (n, nskip, (time.time() - t0) / 60))
    if (n + nskip) and not keep:
        os.remove(arch)
    return 0 if (n + nskip) else 1


# ---- source: local CSD (CCDC Python API, in a sub-process) ---------------------------------
CSD_MISSING = ("CCDC Python not found: give --csd-python PATH\n"
               "  Windows: dir /s /b \"C:\\Program Files\\CCDC\\python.exe\" to find it\n"
               "  macOS  : ls ~/CCDC/*/csd-python-api/miniconda/bin/python")


def find_csd_python(hint=None):
    cands = [hint] if hint else []
    cands += [os.environ.get("CSD_PYTHON", "")]
    home = os.path.expanduser("~")
    for pat in ("CCDC/ccdc-software/csd-python-api/miniconda/bin/python", "CCDC/*/csd-python-api/miniconda/bin/python",
                "CCDC/Python_API_*/miniconda/bin/python", "CCDC/**/miniconda/bin/python"):
        cands += sorted(glob.glob(os.path.join(home, pat), recursive=True))
    cands += sorted(glob.glob("/Applications/CCDC/**/miniconda/bin/python", recursive=True))
    if os.name == "nt":   # Windows: python.exe is at the root of miniconda (not in bin)
        roots = [os.environ.get(k, "") for k in ("ProgramFiles", "ProgramFiles(x86)", "ProgramW6432", "LOCALAPPDATA", "APPDATA")]
        roots += [home, "C:\\"]
        for root in filter(None, roots):
            for pat in ("CCDC/ccdc-software/csd-python-api/miniconda/python.exe", "CCDC/*/csd-python-api/miniconda/python.exe",
                        "CCDC/Python_API_*/miniconda/python.exe", "CCDC/**/miniconda/python.exe"):
                cands += sorted(glob.glob(os.path.join(root, pat), recursive=True), reverse=True)
    for c in cands:
        if c and os.path.isfile(c):
            return c
    return None


def build_csd(con, csd_python, workers, limit=None, rebuild=False):
    py = find_csd_python(csd_python)
    if not py:
        sys.exit(CSD_MISSING)
    worker = os.path.join(HERE, "csd_pm_worker.py")
    print("[CSD] reading the list of refcodes (%s)…" % py, flush=True)
    out = subprocess.run([py, worker, "list"], capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit("CSD worker failed:\n" + out.stderr[-2000:])
    ids, version = [], ""
    for ln in out.stdout.splitlines():
        if ln.startswith("#version"):
            version = ln.split(None, 1)[1] if " " in ln else ""
        elif ln.strip():
            ids.append(ln.strip())
    have = {} if rebuild else known(con, "CSD")
    todo = [(k, i) for k, i in enumerate(ids) if i not in have]
    nmiss = len(todo)
    if limit:
        # sample spread over the whole database (the first, older refcodes are not representative)
        todo = todo[::max(1, len(todo) // limit)][:limit]
    print("[CSD %s] %d refcodes, %d already in the index, %d to process" % (version, len(ids), len(ids) - nmiss, len(todo)))
    con.execute("INSERT OR REPLACE INTO meta VALUES (?,?)", ("csd_version", version))
    con.execute("INSERT OR REPLACE INTO meta VALUES (?,?)", ("csd_python", py))
    con.commit()
    if not todo:
        return 0
    workers = max(1, min(workers, len(todo) // 200 + 1))
    tmp = tempfile.mkdtemp(prefix="pm_csd_")
    q = queue.Queue(maxsize=5000)
    procs = []

    def pump(p):
        for ln in p.stdout:
            q.put(ln)
        q.put(None)

    for w in range(workers):
        tf = os.path.join(tmp, "todo_%d.txt" % w)
        with open(tf, "w") as f:
            f.write("\n".join("%d %s" % t for t in todo[w::workers]) + "\n")
        p = subprocess.Popen([py, worker, "build", "--todo", tf], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        threading.Thread(target=pump, args=(p,), daemon=True).start()
        procs.append(p)
    t0 = time.time()
    done, alive, batch = 0, workers, []
    try:
        while alive:
            ln = q.get()
            if ln is None:
                alive -= 1
                continue
            try:
                rec = json.loads(ln)
            except ValueError:
                continue
            rec["source"] = "CSD"
            rec["stamp"] = version
            rec["info"] = json.dumps(rec.get("info") or {}, ensure_ascii=False)
            batch.append(rec)
            done += 1
            if len(batch) >= 1000:
                insert(con, batch)
                batch = []
                rate = done / (time.time() - t0)
                print("   %d/%d  (%.0f/s, ~%.0f min left)" % (done, len(todo), rate, (len(todo) - done) / rate / 60), flush=True)
    except KeyboardInterrupt:
        print("\ninterrupted: the work done is kept, run the same command again to continue")
    finally:
        insert(con, batch)
        for p in procs:
            p.terminate()
    dt = time.time() - t0
    print("[CSD] %d entries added in %.1f min (%.0f per second with %d workers)" % (done, dt / 60, done / max(dt, 1e-9), workers))
    return done


# ---- reading the index for the search -------------------------------------------------------
def load_index(db):
    """-> dict: ids, bins (n, N_STORE) int32 (-1 = empty), inten float32, hkl int8 (n, N_STORE, 3), cell (n, 6).
    .npz cache next to the database."""
    con = open_db(db)
    n, mx = con.execute("SELECT COUNT(*), COALESCE(MAX(id),0) FROM entries WHERE status='ok'").fetchone()
    tot = con.execute("SELECT COUNT(*) FROM entries").fetchone()[0]
    key = "%d:%d:%d" % (n, mx, tot)
    cache = db + ".cache.npz"
    if os.path.exists(cache):
        try:
            z = np.load(cache)
            if str(z["key"]) == key:
                return {k: z[k] for k in ("ids", "bins", "inten", "hkl", "cell")}
        except Exception:
            pass
    ids = np.zeros(n, np.int64)
    bins = np.full((n, pc.N_STORE), -1, np.int32)
    inten = np.zeros((n, pc.N_STORE), np.float32)
    hkl = np.zeros((n, pc.N_STORE, 3), np.int8)
    cell = np.zeros((n, 6), np.float64)
    for i, row in enumerate(con.execute("SELECT id, lines, a, b, c, al, be, ga FROM entries WHERE status='ok' ORDER BY id")):
        b, x, h = pc.unpack_lines(row[1])
        m = min(len(b), pc.N_STORE)
        ids[i] = row[0]
        bins[i, :m] = b[:m]
        inten[i, :m] = x[:m]
        hkl[i, :m] = h[:m]
        cell[i] = row[2:8]
    out = {"ids": ids, "bins": bins, "inten": inten, "hkl": hkl, "cell": cell}
    try:
        np.savez(cache, key=key, **out)
    except OSError:
        pass
    return out


def get_row(con, ident_or_id):
    cur = con.cursor()
    cur.row_factory = sqlite3.Row
    if isinstance(ident_or_id, (int, np.integer)):
        return cur.execute("SELECT * FROM entries WHERE id=?", (int(ident_or_id),)).fetchone()
    r = cur.execute("SELECT * FROM entries WHERE ident=? ORDER BY source", (ident_or_id,)).fetchone()
    return r or cur.execute("SELECT * FROM entries WHERE ident LIKE ? ORDER BY source", ("%" + ident_or_id + "%",)).fetchone()


def get_cifs(con, rows):
    """CIF text of several entries, read again from their source (a single run of the CCDC Python). -> {id: text}"""
    out = {}
    csd = [r for r in rows if r["source"] == "CSD"]
    if csd:
        py = (con.execute("SELECT value FROM meta WHERE key='csd_python'").fetchone() or [find_csd_python()])[0]
        res = subprocess.run([py, os.path.join(HERE, "csd_pm_worker.py"), "cif"] + [r["ident"] for r in csd], capture_output=True, text=True)
        by_ident = {}
        for ln in res.stdout.splitlines():
            if ln.startswith("{"):
                try:
                    d = json.loads(ln)
                    by_ident[d["ident"]] = d.get("cif", "")
                except ValueError:
                    pass
        for r in csd:
            out[r["id"]] = by_ident.get(r["ident"], "")
    for r in rows:
        if r["source"] != "CSD":
            root = con.execute("SELECT value FROM meta WHERE key=?", ("root:" + r["source"],)).fetchone()[0]
            rel = r["ident"]
            if r["source"] == "COD":
                i = r["ident"]
                rel = json.loads(r["info"] or "{}").get("relpath") or os.path.join(i[0], i[1:3], i[3:5], i + ".cif")
            try:
                with open(os.path.join(root, rel), "r", errors="replace") as f:
                    out[r["id"]] = f.read()
            except OSError:
                out[r["id"]] = ""
    return out


def get_structure(con, row):
    """Read the full structure again from its source (CIF folder or CSD). -> (structure, CIF text)."""
    txt = get_cifs(con, [row])[row["id"]]
    if not txt:
        raise ValueError("structure unreadable in its source")
    return pc.structure_from_cif(txt), txt


def open_in_mercury(cif_text, ident):
    """Write the CIF to a temporary file and open it in Mercury. -> message"""
    path = os.path.join(tempfile.gettempdir(), "pm_%s.cif" % "".join(c if c.isalnum() else "_" for c in ident))
    with open(path, "w") as f:
        f.write(cif_text)
    apps = glob.glob(os.path.expanduser("~/CCDC/**/[Mm]ercury.app"), recursive=True) + glob.glob("/Applications/**/[Mm]ercury.app", recursive=True)
    if sys.platform == "darwin" and apps:
        subprocess.Popen(["open", "-a", apps[0], path])
        return "Opened in Mercury: " + path
    if sys.platform == "darwin":
        subprocess.Popen(["open", path])
        return "Mercury not found in ~/CCDC: CIF opened with the default application (%s)" % path
    if os.name == "nt":
        exes = []
        for root in filter(None, (os.environ.get("ProgramFiles"), os.environ.get("ProgramFiles(x86)"), os.path.expanduser("~"))):
            exes += glob.glob(os.path.join(root, "CCDC", "**", "mercury.exe"), recursive=True)
        if exes:
            subprocess.Popen([sorted(exes)[-1], path])
            return "Opened in Mercury: " + path
        os.startfile(path)
        return "Mercury not found: CIF opened with the default application (%s)" % path
    return "Mercury not found; CIF written here: " + path


def format_info(row):
    info = json.loads(row["info"] or "{}")
    L = ["%s  [%s]" % (row["ident"], row["source"])]

    def add(lab, v):
        if v not in (None, "", [], "?"):
            L.append("  %-22s %s" % (lab, v))

    add("Name", row["name"])
    add("Synonyms", "; ".join(info.get("synonyms") or []))
    add("Formula", row["formula"])
    add("Space group", row["sg"])
    if row["a"]:
        add("Cell (Å, °)", "%.4f %.4f %.4f  %.3f %.3f %.3f" % tuple(row[k] for k in ("a", "b", "c", "al", "be", "ga")))
        add("Volume (Å³)", "%.2f" % row["vol"] if row["vol"] else None)
    add("Z, Z'", " / ".join(str(info[k]) for k in ("z", "zprime") if info.get(k) is not None))
    add("Calc. density", info.get("density"))
    add("Temperature (K)", row["temp_K"])
    add("Pressure", info.get("pressure"))
    add("R factor (%)", info.get("rfac"))
    add("Polymorph", info.get("polymorph"))
    add("Colour / habit", " / ".join(x for x in (info.get("color"), info.get("habit")) if x))
    add("Melting point", info.get("melting_point"))
    add("Disorder", info.get("disorder"))
    add("Remarks", info.get("remarks"))
    add("Authors", info.get("authors"))
    add("Reference", " ".join(str(x) for x in (info.get("journal"), info.get("volume"), info.get("page"), "(%s)" % int(info["year"]) if info.get("year") else None) if x))
    add("DOI", info.get("doi"))
    add("CCDC no.", info.get("ccdc_number"))
    if row["source"] == "COD":
        add("COD page", "https://www.crystallography.net/cod/%s.html" % row["ident"])
    add("Warning", info.get("warning"))
    add("Index status", "%s, %s lines, added on %s" % (row["status"], row["nlines"], row["added"]))
    return "\n".join(L)


def view_in_mercury(con, row):
    st, txt = get_structure(con, row)
    return open_in_mercury(txt, row["ident"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("build", "stats", "info", "view", "bench", "cod-sync"))
    ap.add_argument("ident", nargs="?")
    ap.add_argument("--db", default=pc.default_db())
    ap.add_argument("--csd", action="store_true")
    ap.add_argument("--csd-python")
    ap.add_argument("--cif-dir")
    ap.add_argument("--source", help="name given to the CIF folder (default: the folder name)")
    ap.add_argument("--cod", action="store_true", help="index the local copy of the COD (see cod-sync)")
    ap.add_argument("--cod-dir", help="folder of the local COD copy (default: ~/COD/cif)")
    ap.add_argument("--archive", action="store_true", help="cod-sync: HTTP archive instead of rsync")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--limit", type=int, help="process only N new entries (test)")
    ap.add_argument("--rebuild", action="store_true", help="with --csd: recalculate all entries, including those already in the index")
    a = ap.parse_args()
    if a.cmd == "bench":
        py = find_csd_python(a.csd_python) or sys.exit(CSD_MISSING)
        subprocess.run([py, os.path.join(HERE, "csd_pm_worker.py"), "bench", str(a.limit or 300)])
        return
    con = open_db(a.db)
    if a.cmd == "cod-sync":
        dest = cod_dir(con, a.cod_dir)
        rc = cod_sync(dest, archive=a.archive)
        if rc == 0:
            con.execute("INSERT OR REPLACE INTO meta VALUES (?,?)", ("root:COD", dest))
            con.commit()
            print("Next step:  pm_index.py build --cod")
        sys.exit(rc)
    if a.cmd == "build":
        con.execute("PRAGMA journal_mode=WAL")      # fast writes during the build
        if a.cod:
            build_cod(con, a.cod_dir, a.workers, a.limit, a.rebuild)
        if a.cif_dir:
            build_cif_dir(con, a.cif_dir, a.source or os.path.basename(os.path.abspath(a.cif_dir)), a.workers, a.limit)
        if a.csd:
            build_csd(con, a.csd_python, a.workers, a.limit, a.rebuild)
        if not (a.cif_dir or a.csd or a.cod):
            sys.exit("give --csd, --cod and/or --cif-dir FOLDER")
    if a.cmd == "build":
        con.commit()
        con.execute("PRAGMA journal_mode=DELETE")   # single file, also readable by accounts without write access
        print("Preparing the search cache…", flush=True)
        load_index(a.db)
    if a.cmd in ("build", "stats"):
        print("Index %s (%.1f MB)" % (a.db, os.path.getsize(a.db) / 1e6))
        for src, n, ok, noc, exc in con.execute("SELECT source, COUNT(*), SUM(status='ok'), SUM(status='nocoords'), "
                                                "SUM(status LIKE 'excluded%') FROM entries GROUP BY source"):
            print("  %-12s %8d entries: %d usable, %d without coordinates, %d excluded, %d with errors" % (src, n, ok, noc, exc, n - ok - noc - exc))
        for st, n in con.execute("SELECT status, COUNT(*) FROM entries WHERE source='COD' AND status LIKE 'excluded%' "
                                 "AND status NOT LIKE 'excluded: duplicate%' GROUP BY status"):
            print("       COD %-28s %d" % (st, n))
        ndup = con.execute("SELECT COUNT(*) FROM entries WHERE source='COD' AND status LIKE 'excluded: duplicate%'").fetchone()[0]
        if ndup:
            print("       COD excluded: duplicate          %d" % ndup)
    if a.cmd in ("info", "view"):
        row = get_row(con, a.ident)
        if row is None:
            sys.exit("unknown entry: %s" % a.ident)
        print(format_info(row))
        if a.cmd == "view":
            print(view_in_mercury(con, row))


if __name__ == "__main__":
    main()
