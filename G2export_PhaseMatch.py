# -*- coding: utf-8 -*-
"""Phase identification (search-match) in GSAS-II — interactive window.

Menu: Export -> Entire project as -> (user) Phase search (search-match)

The program ranks the references of the index (local CSD, COD, CIF folders) against the open
pattern; the user looks at the overlay, accepts a phase, and the next search works on what
remains. Files needed in the same folder: pm_session.py, pm_search.py, pm_index.py, pm_core.py,
pm_f0.py, pm_gpx.py, pm_plot.py, csd_pm_worker.py.
"""
import os
import sys
import threading
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

try:
    from .. import GSASIIfiles as G2fil
except Exception:
    try:
        from GSASII import GSASIIfiles as G2fil
    except Exception:
        import GSASIIfiles as G2fil
import wx

def _default_db():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        import pm_core
        return pm_core.default_db()
    except Exception:
        return os.path.expanduser("~/.GSASII/pm_index.sqlite")


DEFAULT_DB = _default_db()


def tree_patterns(G2frame):
    """Powder histograms of the open project tree (no save needed). -> {name: (data, children)}"""
    tree = G2frame.GPXtree
    out = {}
    item, cookie = tree.GetFirstChild(G2frame.root)
    while item:
        name = tree.GetItemText(item)
        if name.startswith("PWDR"):
            sub = {}
            item2, cookie2 = tree.GetFirstChild(item)
            while item2:
                sub[tree.GetItemText(item2)] = tree.GetItemPyData(item2)
                item2, cookie2 = tree.GetNextChild(item, cookie2)
            out[name] = (tree.GetItemPyData(item)[1], sub)
        item, cookie = tree.GetNextChild(G2frame.root, cookie)
    return out


class PhaseMatchFrame(wx.Frame):
    def __init__(self, parent, pat, db, outdir, project=""):
        wx.Frame.__init__(self, parent, title="Phase search — " + pat["name"][:80], size=(1500, 880))
        import pm_session
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg, NavigationToolbar2WxAgg
        self.session = pm_session.Session(pat, db)
        self.outdir = outdir
        self.project = project
        self._g2frame = parent          # to find the project path if it is saved later
        # results file <project>_phases.json, updated each time a phase is accepted or removed
        self.results_path = (os.path.splitext(project)[0] + "_phases.json") if project else None
        self._wrote = False
        self.cands = []
        self.busy = False
        self._thread = None
        self.CreateStatusBar()

        split = wx.SplitterWindow(self, style=wx.SP_LIVE_UPDATE)
        left = wx.Panel(split)
        right = wx.Panel(split)

        # ---- left column ----
        v = wx.BoxSizer(wx.VERTICAL)
        v.Add(wx.StaticText(left, label="Accepted phases"), 0, wx.ALL, 4)
        self.acc_list = wx.ListCtrl(left, style=wx.LC_REPORT | wx.LC_SINGLE_SEL, size=(-1, 120))
        for i, (lab, w) in enumerate((("no.", 30), ("Identifier", 110), ("Name", 200), ("Share %", 60), ("≈ wt %", 75))):
            self.acc_list.InsertColumn(i, lab, width=w)
        v.Add(self.acc_list, 0, wx.EXPAND | wx.LEFT | wx.RIGHT, 4)
        h = wx.BoxSizer(wx.HORIZONTAL)
        self.btn_remove = wx.Button(left, label="Remove the selected phase")
        self.btn_export = wx.Button(left, label="Export the accepted phases…")
        h.Add(self.btn_remove, 0, wx.RIGHT, 6)
        h.Add(self.btn_export, 0)
        v.Add(h, 0, wx.ALL, 4)

        self.cand_label = wx.StaticText(left, label="Candidates")
        v.Add(self.cand_label, 0, wx.ALL, 4)
        self.cand_list = wx.ListCtrl(left, style=wx.LC_REPORT | wx.LC_SINGLE_SEL)
        for i, (lab, w) in enumerate((("no.", 30), ("Identifier", 100), ("Name", 170), ("Valid. %", 62), ("Cover. %", 58), ("Contrast", 64), ("T (K)", 48), ("Equiv.", 48))):
            self.cand_list.InsertColumn(i, lab, width=w)
        v.Add(self.cand_list, 1, wx.EXPAND | wx.LEFT | wx.RIGHT, 4)
        h = wx.BoxSizer(wx.HORIZONTAL)
        self.btn_accept = wx.Button(left, label="Accept this phase")
        self.btn_mercury = wx.Button(left, label="View in Mercury")
        h.Add(self.btn_accept, 0, wx.RIGHT, 6)
        h.Add(self.btn_mercury, 0)
        v.Add(h, 0, wx.ALL, 4)

        self.info = wx.TextCtrl(left, style=wx.TE_MULTILINE | wx.TE_READONLY | wx.TE_DONTWRAP, size=(-1, 230))
        self.info.SetFont(wx.Font(11, wx.FONTFAMILY_TELETYPE, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL))
        v.Add(self.info, 0, wx.EXPAND | wx.LEFT | wx.RIGHT, 4)

        h = wx.BoxSizer(wx.HORIZONTAL)
        h.Add(wx.StaticText(left, label="Required elements:"), 0, wx.ALIGN_CENTER_VERTICAL | wx.RIGHT, 4)
        self.txt_elements = wx.TextCtrl(left, value="", size=(110, -1))
        self.chk_strict = wx.CheckBox(left, label="no others")
        h.Add(self.txt_elements, 0, wx.RIGHT, 6)
        h.Add(self.chk_strict, 0, wx.ALIGN_CENTER_VERTICAL)
        v.Add(h, 0, wx.ALL, 4)
        h = wx.BoxSizer(wx.HORIZONTAL)
        h.Add(wx.StaticText(left, label="Candidates per round:"), 0, wx.ALIGN_CENTER_VERTICAL | wx.RIGHT, 4)
        self.spin_n = wx.SpinCtrl(left, min=4, max=30, initial=10, size=(60, -1))
        self.btn_search = wx.Button(left, label="Search again")
        h.Add(self.spin_n, 0, wx.RIGHT, 8)
        h.Add(self.btn_search, 0)
        v.Add(h, 0, wx.ALL, 4)
        left.SetSizer(v)

        # ---- plot ----
        self.fig = Figure(figsize=(9, 7), dpi=100)
        self.canvas = FigureCanvasWxAgg(right, -1, self.fig)
        self.toolbar = NavigationToolbar2WxAgg(self.canvas)
        self.toolbar.Realize()
        rv = wx.BoxSizer(wx.VERTICAL)
        rv.Add(self.canvas, 1, wx.EXPAND)
        rv.Add(self.toolbar, 0, wx.EXPAND)
        right.SetSizer(rv)
        split.SplitVertically(left, right, 600)
        split.SetMinimumPaneSize(300)

        self.btn_accept.Bind(wx.EVT_BUTTON, self.on_accept)
        self.btn_remove.Bind(wx.EVT_BUTTON, self.on_remove)
        self.btn_export.Bind(wx.EVT_BUTTON, self.on_export)
        self.btn_mercury.Bind(wx.EVT_BUTTON, self.on_mercury)
        self.btn_search.Bind(wx.EVT_BUTTON, self.on_search)
        self.cand_list.Bind(wx.EVT_LIST_ITEM_SELECTED, self.on_select)
        self.cand_list.Bind(wx.EVT_LIST_ITEM_ACTIVATED, self.on_accept)
        self.Bind(wx.EVT_CLOSE, self.on_close)
        self._alive = True
        self.redraw()
        self.start(self._load_and_propose, self.show_candidates)

    # ---- background work ------------------------------------------------------------------
    def status(self, msg):
        if self._alive:
            wx.CallAfter(self._set_status, msg)

    def _set_status(self, msg):
        if self._alive:
            self.SetStatusText(msg)

    def start(self, work, done):
        if self.busy:
            return
        self.busy = True
        self.enable(False)

        def target():
            res, err = None, None
            try:
                res = work()
            except Exception:
                err = traceback.format_exc()
            wx.CallAfter(self._finish, done, res, err)

        self._thread = threading.Thread(target=target, daemon=True)
        self._thread.start()

    def _finish(self, done, res, err):
        if not self._alive:
            return
        self.busy = False
        self.enable(True)
        if err:
            self.SetStatusText("Error during the calculation.")
            wx.MessageBox(err[-1500:], "Phase search: error", wx.OK | wx.ICON_ERROR, self)
            return
        done(res)

    def enable(self, on):
        for b in (self.btn_accept, self.btn_remove, self.btn_export, self.btn_mercury, self.btn_search):
            b.Enable(on)

    def _load_and_propose(self):
        if self.session.ix is None:
            n = self.session.load(self.status)
            self.status("Index: %d references." % n)
        return self.session.propose(self.status)

    def _propose(self):
        return self.session.propose(self.status)

    # ---- display --------------------------------------------------------------------------
    def current(self):
        i = self.cand_list.GetFirstSelected()
        return self.cands[i] if 0 <= i < len(self.cands) else None

    def redraw(self, cand=None, keep_zoom=False):
        import pm_plot
        xlim = None
        if keep_zoom and self.fig.axes:
            xlim = self.fig.axes[0].get_xlim()
        pm_plot.draw(self.fig, self.session, cand, keep_xlim=xlim)
        self.canvas.draw()

    def show_accepted(self):
        self.acc_list.DeleteAllItems()
        for i, a in enumerate(self.session.accepted):
            self.acc_list.InsertItem(i, str(i + 1))
            self.acc_list.SetItem(i, 1, a.get("label") or a["ident"])
            self.acc_list.SetItem(i, 2, a["name"])
            self.acc_list.SetItem(i, 3, "%.0f" % (100 * a.get("share", 0)))
            self.acc_list.SetItem(i, 4, "%.0f" % (100 * a["wt"]) if a.get("wt") is not None else "-")
            self.acc_list.SetItemTextColour(i, wx.Colour(a["color"]))

    def show_candidates(self, cands):
        self.cands = cands or []
        self.cand_list.DeleteAllItems()
        for i, c in enumerate(self.cands):
            self.cand_list.InsertItem(i, str(i + 1))
            self.cand_list.SetItem(i, 1, c.get("label") or c["ident"])
            self.cand_list.SetItem(i, 2, c["name"])
            self.cand_list.SetItem(i, 3, "%.0f" % (100 * c["s3"]))
            self.cand_list.SetItem(i, 4, "%.0f" % (100 * c["cover"]))
            self.cand_list.SetItem(i, 5, "%.1f" % c["contrast"])
            self.cand_list.SetItem(i, 6, "%.0f" % c["temp_K"] if c["temp_K"] else "-")
            self.cand_list.SetItem(i, 7, str(len(c["equiv"])))
        self.cand_label.SetLabel("Candidates — round %d (on what remains to be explained)" % self.session.round)
        self.show_accepted()
        if self.cands:
            self.cand_list.Select(0)
            self.on_select(None)              # in case a programmatic selection does not fire the event
            self.SetStatusText("Round %d: %d candidate phases. Select one to overlay it, \"Accept\" to go on." % (self.session.round, len(self.cands)))
        else:
            self.info.SetValue("")
            self.redraw()
            self.SetStatusText("No candidate: not enough peaks left, or the filter is too strict.")

    def on_select(self, event):
        c = self.current()
        if c is None:
            return
        txt = ["Validated %5.1f %%  share of what remains explained by the structure, with a fitted cell" % (100 * c["s3"]),
               "Coverage  %4.0f %%  share of the candidate's calculated lines present in the pattern" % (100 * c["cover"]),
               "Contrast  %4.1f    ratio to the best of the other candidates (above 2: clear-cut)" % c["contrast"],
               "Fitted cell  %.4f %.4f %.4f  %.3f %.3f %.3f" % tuple(c["cell"]), "", c["info"]]
        if c["equiv"]:
            txt += ["", "Other entries of the same phase: " + ", ".join(c["equiv"][:12])]
        self.info.SetValue("\n".join(txt))
        self.redraw(c, keep_zoom=True)

    # ---- results file ---------------------------------------------------------------------
    def save_results(self, quiet=True):
        """Write the current state to <project>_phases.json. If the project had no file when the window was
        opened but has been saved since, its path is picked up now."""
        if not self.results_path:
            proj = getattr(self._g2frame, "GSASprojectfile", "") or ""
            if proj:
                self.project = proj
                self.results_path = os.path.splitext(proj)[0] + "_phases.json"
        if not self.results_path:
            self.SetStatusText("Project not saved: results not written to <project>_phases.json "
                               "(File > Save project, then accept the phase again).")
            return False
        try:
            self.session.save_results(self.results_path, self.project)
            self._wrote = True
            if not quiet:
                self.SetStatusText("Results saved: " + self.results_path)
            return True
        except Exception as ex:
            self.SetStatusText("Results not saved (%s)" % ex)
            return False

    def sync_results(self):
        """After "Accept" or "Remove": the file is updated; if no phase is left, the file written during this
        session is removed (the "no phase found" question is asked when the window closes)."""
        if self.session.accepted:
            self.save_results(quiet=False)
        elif self._wrote and self.results_path and os.path.exists(self.results_path):
            try:
                os.remove(self.results_path)
            except OSError:
                pass
            self._wrote = False

    # ---- actions --------------------------------------------------------------------------
    def on_accept(self, event):
        c = self.current()
        if c is None or self.busy:
            return
        self.session.accept(c)
        self.sync_results()
        self.show_accepted()
        self.cand_list.DeleteAllItems()
        self.cands = []
        self.redraw(keep_zoom=True)
        self.start(self._propose, self.show_candidates)

    def on_remove(self, event):
        i = self.acc_list.GetFirstSelected()
        if i < 0:
            i = len(self.session.accepted) - 1
        if i < 0 or self.busy:
            return
        self.session.remove(i)
        self.sync_results()
        self.show_accepted()
        self.cand_list.DeleteAllItems()
        self.cands = []
        self.redraw(keep_zoom=True)
        self.start(self._propose, self.show_candidates)

    def on_search(self, event):
        if self.busy:
            return
        els = self.txt_elements.GetValue().replace(",", " ").split()
        els = [e[0].upper() + e[1:].lower() for e in els]
        strict = self.chk_strict.GetValue()
        self.session.n3 = int(self.spin_n.GetValue())

        def work():
            if self.session.ix is None:
                self.session.load(self.status)
            n = self.session.set_filter(None, els or None, strict)
            self.status("%d references after filtering." % n)
            return self.session.propose(self.status)

        self.cand_list.DeleteAllItems()
        self.cands = []
        self.start(work, self.show_candidates)

    def on_mercury(self, event):
        c = self.current()
        if c is None:
            i = self.acc_list.GetFirstSelected()
            c = self.session.accepted[i] if 0 <= i < len(self.session.accepted) else None
        if c is None:
            return
        import pm_index
        try:
            self.SetStatusText(pm_index.open_in_mercury(c["cif"], c["ident"]))
        except Exception as ex:
            wx.MessageBox(str(ex), "Mercury", wx.OK | wx.ICON_WARNING, self)

    def on_export(self, event):
        if not self.session.accepted:
            wx.MessageBox("No accepted phase.", "Export", wx.OK | wx.ICON_INFORMATION, self)
            return
        dlg = wx.DirDialog(self, "Folder for the CIF files of the accepted phases", defaultPath=self.outdir if os.path.isdir(os.path.dirname(self.outdir)) else "")
        try:
            if dlg.ShowModal() != wx.ID_OK:
                return
            out = dlg.GetPath()
        finally:
            dlg.Destroy()
        try:
            files = self.session.export(out)
            self.save_results()
        except Exception as ex:
            wx.MessageBox(str(ex), "Export", wx.OK | wx.ICON_ERROR, self)
            return
        wx.MessageBox("%d CIF files (fitted cell) and phases_retenues.csv written to:\n%s\n\nFor refinement: Import > Phase > from CIF file." % (len(files), out),
                      "Export", wx.OK | wx.ICON_INFORMATION, self)

    def on_close(self, event):
        try:
            s = self.session
            if self.results_path and s.searched and not s.accepted and not self.busy:
                old = os.path.exists(self.results_path)
                msg = ("No phase was accepted.\n\nSave \"no matching phase found\" in the results file (<project>_phases.json)?"
                       + ("\n(the result of a previous search will be replaced)" if old else ""))
                if wx.MessageBox(msg, "Phase search", wx.YES_NO | wx.NO_DEFAULT | wx.ICON_QUESTION, self) == wx.YES:
                    self.save_results()
        except Exception:
            traceback.print_exc()
        self._alive = False
        event.Skip()


class ExportPhaseMatch(G2fil.ExportBaseclass):
    """Opens the phase-search window for a powder histogram of the project."""

    def __init__(self, G2frame):
        super(self.__class__, self).__init__(G2frame=G2frame, formatName="Phase search (search-match)", extension=".csv",
                                             longFormatName="Phase identification against the CSD / COD / CIF index (interactive window)")
        self.exporttype = ["project"]

    def Exporter(self, event=None):
        G2frame = self.G2frame
        try:
            import pm_gpx
            if not os.path.exists(DEFAULT_DB):
                cmd = ('"%s" "%s" build --csd' % (sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "pm_index.py"))
                       if os.name == "nt" else
                       "cd ~/.GSASII/exports\n  caffeinate -i %s pm_index.py build --csd" % sys.executable)
                wx.MessageBox("Index not found: %s\n\nBuild it once in a terminal:\n  %s" % (DEFAULT_DB, cmd),
                              "Phase search", wx.OK | wx.ICON_WARNING, G2frame)
                return
            pats = tree_patterns(G2frame)
            names = [n for n in pats if not n.startswith("PWDR Autobkg")] or list(pats)
            if not names:
                wx.MessageBox("No powder histogram in the project.", "Phase search", wx.OK | wx.ICON_WARNING, G2frame)
                return
            name = names[0]
            if len(names) > 1:
                dlg = wx.SingleChoiceDialog(G2frame, "Histogram to analyse", "Phase search", names)
                try:
                    if dlg.ShowModal() != wx.ID_OK:
                        return
                    name = dlg.GetStringSelection()
                finally:
                    dlg.Destroy()
            data, sub = pats[name]
            pat = pm_gpx.pattern_from_parts(name, data, sub["Instrument Parameters"][0], sub["Limits"][1])
            proj = getattr(G2frame, "GSASprojectfile", "") or ""
            outdir = (os.path.splitext(proj)[0] + "_pm") if proj else os.path.expanduser("~/pm_resultats")
            frame = PhaseMatchFrame(G2frame, pat, DEFAULT_DB, outdir, proj)
            frame.Show()
            if not proj:
                wx.MessageBox("The project is not saved yet.\n\nYou can search for phases, but for the result to be "
                              "written to <project>_phases.json, save the project "
                              "(File > Save project) before accepting phases - or accept them again after "
                              "saving.", "Phase search", wx.OK | wx.ICON_INFORMATION, frame)
        except Exception:
            wx.MessageBox(traceback.format_exc()[-1500:], "Phase search: error", wx.OK | wx.ICON_ERROR, G2frame)
