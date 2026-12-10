"""3D Slicer scripted module: Evans, semi-Evans, z-Evans, callosal angle and
ventricular volumes / asymmetry from an aseg-style label volume
(FreeSurfer, FastSurfer or SynthSeg labels).

Manual installation (development):
  Edit > Application Settings > Modules > Additional module paths
  -> add the folder that contains this file, restart Slicer.
The computation lives in the `ventricle_indices` package two folders up
(repository root); this file adds that folder to sys.path.
"""
import os
import sys

import numpy as np
import qt
import slicer
import vtk
from slicer.ScriptedLoadableModule import (ScriptedLoadableModule, ScriptedLoadableModuleLogic,
                                          ScriptedLoadableModuleWidget)

_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

LINE_PREFIX = "VI_"
LINE_STYLE = {  # name: (label, colour)
    "evans_frontal_horns": ("EI frontal horns", (1.0, 0.82, 0.40)),
    "evans_inner_skull_max": ("EI inner skull (max)", (0.18, 0.53, 0.67)),
    "evans_inner_skull_same_slice": ("EI inner skull (same slice)", (0.45, 0.75, 0.85)),
    "falx_line": ("Falx line", (0.85, 0.85, 0.85)),
    "z_evans_frontal_horn": ("z-Evans frontal horn", (1.0, 0.82, 0.40)),
    "z_evans_inner_skull": ("z-Evans inner skull", (0.18, 0.53, 0.67)),
}


class VentricleIndices(ScriptedLoadableModule):
    def __init__(self, parent):
        ScriptedLoadableModule.__init__(self, parent)
        parent.title = "Ventricle Indices"
        parent.categories = ["Quantification"]
        parent.contributors = ["Niyazi Acer"]
        parent.helpText = (
            "Evans index, semi-Evans (incl. Arslan & Unal Ozdemir 2020), z-Evans, callosal angle and "
            "regional ventricular volumes with left-right asymmetry, from an aseg-style label volume "
            "(FreeSurfer / FastSurfer / SynthSeg). Pre-release, not validated: do not use for clinical decisions.")
        parent.acknowledgementText = "github.com/niyaziacer/SlicerVentricleIndices"


# ----------------------------------------------------------------------------
class VentricleIndicesWidget(ScriptedLoadableModuleWidget):
    def setup(self):
        ScriptedLoadableModuleWidget.setup(self)
        self.logic = VentricleIndicesLogic()

        box = qt.QGroupBox("Inputs")
        form = qt.QFormLayout(box)
        self.layout.addWidget(box)

        self.segSelector = slicer.qMRMLNodeComboBox()
        self.segSelector.nodeTypes = ["vtkMRMLLabelMapVolumeNode", "vtkMRMLScalarVolumeNode"]
        self.segSelector.noneEnabled = False
        self.segSelector.addEnabled = False
        self.segSelector.removeEnabled = False
        self.segSelector.setMRMLScene(slicer.mrmlScene)
        self.segSelector.setToolTip(
            "Either an aseg-style label volume (FreeSurfer aparc+aseg, FastSurfer aparc.DKTatlas+aseg.deep, SynthSeg), "
            "or a T1-weighted image: then SynthSeg 2.0 (SynthSeg extension) segments it first.")
        form.addRow("Input (labels or T1):", self.segSelector)

        self.icvSelector = slicer.qMRMLNodeComboBox()
        self.icvSelector.nodeTypes = ["vtkMRMLLabelMapVolumeNode", "vtkMRMLScalarVolumeNode"]
        self.icvSelector.noneEnabled = True
        self.icvSelector.addEnabled = False
        self.icvSelector.removeEnabled = False
        self.icvSelector.setMRMLScene(slicer.mrmlScene)
        self.icvSelector.setToolTip(
            "Optional intracranial mask (> 0), e.g. HoliAtlas structure_in or FreeSurfer brainmask. "
            "None: all segmentation labels are used (good for SynthSeg, underestimates for FreeSurfer/FastSurfer).")
        form.addRow("Intracranial mask (optional):", self.icvSelector)

        self.minFrontal = qt.QDoubleSpinBox()
        self.minFrontal.setRange(0.0, 30.0)
        self.minFrontal.setSingleStep(1.0)
        self.minFrontal.setValue(10.0)
        self.minFrontal.setSuffix(" mm")
        self.minFrontal.setToolTip("An axial slice is searched for the Evans width only if both frontal horns "
                                   "reach this far anterior to the foramen of Monro.")
        form.addRow("Min. frontal horn extent:", self.minFrontal)

        self.drawCheck = qt.QCheckBox("Draw measurement lines")
        self.drawCheck.checked = True
        form.addRow(self.drawCheck)
        self.alignCheck = qt.QCheckBox("Align slice views to the measurement frame")
        self.alignCheck.checked = True
        form.addRow(self.alignCheck)

        self.applyButton = qt.QPushButton("Compute")
        self.applyButton.toolTip = "Compute the ventricular indices (about 20-70 s)"
        self.layout.addWidget(self.applyButton)
        self.applyButton.connect("clicked(bool)", self.onApply)

        self.status = qt.QLabel("")
        self.status.wordWrap = True
        self.layout.addWidget(self.status)

        outBox = qt.QGroupBox("Results")
        outLayout = qt.QVBoxLayout(outBox)
        self.layout.addWidget(outBox)
        self.tableView = slicer.qMRMLTableView()
        self.tableView.setMRMLScene(slicer.mrmlScene)
        self.tableView.setMinimumHeight(320)
        outLayout.addWidget(self.tableView)
        row = qt.QHBoxLayout()
        self.excelButton = qt.QPushButton("Export to Excel...")
        self.excelButton.enabled = False
        row.addWidget(self.excelButton)
        self.saveButton = qt.QPushButton("Save as JSON...")
        self.saveButton.enabled = False
        row.addWidget(self.saveButton)
        outLayout.addLayout(row)
        self.saveButton.connect("clicked(bool)", self.onSave)
        self.excelButton.connect("clicked(bool)", self.onExcel)

        self.layout.addStretch(1)
        self.lastResult = None

    def onApply(self):
        seg = self.segSelector.currentNode()
        if seg is None:
            slicer.util.errorDisplay("Select a segmentation label volume.")
            return
        self.status.text = ("Computing... (about 20-70 s; a T1 is first segmented with SynthSeg, "
                            "which takes a few minutes)")
        slicer.app.processEvents()
        qt.QApplication.setOverrideCursor(qt.Qt.WaitCursor)
        try:
            res, table = self.logic.process(seg, self.icvSelector.currentNode(),
                                            min_frontal_extent_mm=self.minFrontal.value,
                                            draw_lines=self.drawCheck.checked,
                                            align_views=self.alignCheck.checked)
        except Exception as e:
            import traceback
            traceback.print_exc()
            self.status.text = "Failed: " + str(e)
            return
        finally:
            qt.QApplication.restoreOverrideCursor()
        self.tableView.setMRMLTableNode(table)
        self.tableView.resizeColumnsToContents()
        self.lastResult = res
        self.lastSegNode = self.logic.lastInputNode
        self.saveButton.enabled = True
        self.excelButton.enabled = True
        if res.notes:
            self.status.text = "Notes: " + "; ".join(res.notes)
        else:
            self.status.text = (f"Evans {res.evans_index:.3f} | z-Evans {res.z_evans_index:.3f} | "
                                f"lateral ventricle AI {res.vol_ai_pct.get('lateral', float('nan')):.1f} %")

    def _defaultPath(self, ext):
        node = getattr(self, "lastSegNode", None)
        name = node.GetName() if node else "ventricle"
        sn = node.GetStorageNode() if node else None
        folder = os.path.dirname(sn.GetFileName()) if sn and sn.GetFileName() else ""
        fname = f"{name}_ventricle_indices.{ext}"
        return os.path.join(folder, fname) if folder else fname

    def onSave(self):
        if self.lastResult is None:
            return
        path = qt.QFileDialog.getSaveFileName(None, "Save results", self._defaultPath("json"), "JSON (*.json)")
        if path:
            import json
            with open(path, "w") as f:
                json.dump(self.lastResult.to_dict(), f, indent=2)

    def onExcel(self):
        if self.lastResult is None:
            return
        path = qt.QFileDialog.getSaveFileName(None, "Export to Excel", self._defaultPath("xlsx"), "Excel (*.xlsx)")
        if not path:
            return
        try:
            self.logic.export_excel(self.lastResult, path, self.lastSegNode.GetName() if self.lastSegNode else "")
            self.status.text = "Saved: " + path
        except Exception as e:
            import traceback
            traceback.print_exc()
            slicer.util.errorDisplay("Excel export failed: " + str(e))


# ----------------------------------------------------------------------------
def volume_array_ijk(node):
    """Voxel array indexed (i, j, k) and its IJK->RAS (world) matrix, including a linear parent transform."""
    arr = slicer.util.arrayFromVolume(node)  # (k, j, i)
    arr = np.ascontiguousarray(np.transpose(arr, (2, 1, 0)))
    m = vtk.vtkMatrix4x4()
    node.GetIJKToRASMatrix(m)
    aff = slicer.util.arrayFromVTKMatrix(m)
    tnode = node.GetParentTransformNode()
    if tnode is not None:
        if not tnode.IsTransformToWorldLinear():
            raise ValueError(f"{node.GetName()} is under a non-linear transform; harden or remove it first.")
        w = vtk.vtkMatrix4x4()
        tnode.GetMatrixTransformToWorld(w)
        aff = slicer.util.arrayFromVTKMatrix(w) @ aff
    return arr, aff


class VentricleIndicesLogic(ScriptedLoadableModuleLogic):

    lastInputNode = None

    @staticmethod
    def is_label_volume(node):
        """Label map node, or a scalar volume that holds aseg ventricle labels."""
        if node.IsA("vtkMRMLLabelMapVolumeNode"):
            return True
        a = slicer.util.arrayFromVolume(node)
        if not np.issubdtype(a.dtype, np.integer) and not np.allclose(a[::4, ::4, ::4], np.rint(a[::4, ::4, ::4])):
            return False
        u = set(np.unique(a[::2, ::2, ::2]).tolist())
        # aseg/SynthSeg label sets never use the values 19-23; an intensity image does
        return len(u) < 400 and {4, 43, 14} <= u and not set(range(19, 24)) <= u

    def synthseg_labels(self, t1_node):
        """Segment a T1 with the SynthSeg extension (SynthSeg 2.0) and return a label map node."""
        try:
            synth = slicer.util.getModuleLogic("SlicerSynthSeg")
        except Exception:
            synth = None
        if synth is None:
            raise RuntimeError("The input is not a label volume, and the SynthSeg extension (needed to segment a T1) "
                               "is not installed. Install 'SynthSeg' from the Extensions Manager, or select a "
                               "segmentation (aseg-style labels).")
        if not synth.isConfigured() or synth.needsTensorFlowInstall():
            raise RuntimeError("SynthSeg is not set up yet. Open the SynthSeg module once, run it on any image "
                               "(it installs TensorFlow and downloads the models), then come back.")
        models_dir, missing = synth.missingModels("v2")
        if missing:
            import SlicerSynthSeg as SS
            if not slicer.util.confirmOkCancelDisplay(
                    "SynthSeg 2.0 needs these model files:\n  " + "\n  ".join(missing) +
                    "\n\nDownload them now (about 50 MB each)? Models by B. Billot, J.E. Iglesias et al.",
                    windowTitle="Download SynthSeg models"):
                raise RuntimeError("SynthSeg models not downloaded.")
            done, failed = SS.downloadModelsWithProgress(slicer.util.mainWindow(), models_dir, missing)
            if failed:
                raise RuntimeError("Could not download: " + ", ".join(failed))

        # SynthSeg works at 1 mm; finer input only costs memory (out-of-memory errors seen at 16 GB)
        src = t1_node
        tmp_nodes = []
        if min(t1_node.GetSpacing()) < 0.9:
            src = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLScalarVolumeNode", t1_node.GetName() + "_1mm")
            tmp_nodes.append(src)
            slicer.cli.runSync(slicer.modules.resamplescalarvolume, None, {
                "InputVolume": t1_node.GetID(), "OutputVolume": src.GetID(),
                "outputPixelSpacing": "1,1,1", "interpolationType": "linear"})
            src.SetName(t1_node.GetName())

        sn = t1_node.GetStorageNode()
        folder = os.path.dirname(sn.GetFileName()) if sn and sn.GetFileName() else None
        import tempfile
        out = os.path.join(folder or tempfile.gettempdir(), t1_node.GetName() + "_SynthSeg2.0_labels.nii.gz")
        try:
            seg_node, table = synth.process(src, "v2", out)
        finally:
            for n in tmp_nodes:
                slicer.mrmlScene.RemoveNode(n)
        if not os.path.exists(out):
            raise RuntimeError("SynthSeg did not save its label map: " + str(synth.segmentationSaveError))
        # keep SynthSeg's own outputs but hidden; we measure on the label map
        if seg_node is not None and seg_node.GetDisplayNode():
            seg_node.GetDisplayNode().SetVisibility(False)
        label = slicer.util.loadLabelVolume(out)
        label.SetName(t1_node.GetName() + "_SynthSeg2.0")
        slicer.util.setSliceViewerLayers(background=t1_node)
        return label

    def process(self, seg_node, icv_node=None, min_frontal_extent_mm=10.0, draw_lines=True, align_views=True):
        try:
            import scipy  # noqa: F401
        except ImportError:
            slicer.util.pip_install("scipy")
        from ventricle_indices.core import compute_array, LV_L, LV_R, V3

        self.lastInputNode = seg_node
        if not self.is_label_volume(seg_node):
            seg_node = self.synthseg_labels(seg_node)  # T1 -> SynthSeg labels
            icv_node = None  # SynthSeg labels extra-cerebral CSF: all labels = intracranial cavity

        seg, aff = volume_array_ijk(seg_node)
        seg = np.rint(seg).astype(np.int32)
        present = set(np.unique(seg).tolist())
        missing = [n for n, l in (("left lateral ventricle (4)", LV_L), ("right lateral ventricle (43)", LV_R),
                                  ("third ventricle (14)", V3)) if l not in present]
        if missing:
            raise ValueError("The label volume has no " + ", ".join(missing) +
                             ". Load an aseg-style segmentation (FreeSurfer/FastSurfer/SynthSeg labels).")
        icv = icv_aff = None
        if icv_node is not None:
            icv, icv_aff = volume_array_ijk(icv_node)

        res = compute_array(seg, aff, icv=icv, icv_affine=icv_aff,
                            min_frontal_extent_mm=min_frontal_extent_mm)
        table = self.result_table(res, seg_node.GetName())
        self.show_ventricle_outline(seg_node, seg)
        if draw_lines:
            self.draw_lines(res)
        if align_views and res.frame_axes_ras and res.landmarks_ras:
            self.align_views(res)
        return res, table

    # ------------------------------------------------------------------
    @staticmethod
    def result_rows(res):
        f = lambda v, n=3: "" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.{n}f}"
        rows = [
            ("Evans index (max inner width, any slice)", f(res.evans_index), ""),
            ("Evans index (inner width, same slice)", f(res.evans_index_same_slice), ""),
            ("Evans index range, EI slice +-2 mm", " - ".join(f(v) for v in res.evans_index_slice_range), ""),
            ("Frontal horn width", f(res.fh_width, 1), "mm"),
            ("Inner skull width, max", f(res.icv_width_max, 1), "mm"),
            ("Semi-Evans left (Arslan 2020)", f(res.semi_evans_left_arslan), ""),
            ("Semi-Evans right (Arslan 2020)", f(res.semi_evans_right_arslan), ""),
            ("Septum shift from falx line (+ = right)", f(res.septum_shift_falx_mm, 1), "mm"),
            ("Semi-Evans left (septum / half max width)", f(res.semi_evans_left_septum), ""),
            ("Semi-Evans right (septum / half max width)", f(res.semi_evans_right_septum), ""),
            ("z-Evans index", f(res.z_evans_index), ""),
            ("Callosal angle (PC +-2 mm mean)", f(res.callosal_angle_deg, 1), "deg"),
            ("Callosal angle range", " - ".join(f(v, 1) for v in res.callosal_angle_range), "deg"),
            ("Intracranial volume", f(res.icv_ml, 1), "mL"),
        ]
        for k, v in res.vol.items():
            rows.append((f"Volume {k}", f(v, 2), "%" if k.endswith("pct_icv") else "mL"))
        for k, v in res.vol_ai_pct.items():
            rows.append((f"Asymmetry index {k} (R-L)/mean", f(v, 1), "%"))
        rows.append(("Orientation", res.orientation_source, ""))
        rows.append(("Intracranial mask", res.icv_source, ""))
        for n in res.notes:
            rows.append(("Note", n, ""))
        return rows

    def export_excel(self, res, path, name=""):
        try:
            import openpyxl
        except ImportError:
            slicer.util.pip_install("openpyxl")
            import openpyxl
        import datetime
        from openpyxl.styles import Font
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Results"
        ws.append(["Subject", name])
        ws.append(["Date", datetime.datetime.now().strftime("%Y-%m-%d %H:%M")])
        try:
            import ventricle_indices
            ws.append(["ventricle_indices version", ventricle_indices.__version__])
        except Exception:
            pass
        ws.append([])
        ws.append(["Measure", "Value", "Unit"])
        for c in ws[ws.max_row]:
            c.font = Font(bold=True)
        for measure, value, unit in self.result_rows(res):
            try:
                v = float(value)
            except (TypeError, ValueError):
                v = value
            ws.append([measure, v, unit])
        ws.column_dimensions["A"].width = 52
        ws.column_dimensions["B"].width = 18
        # one row per subject: easy to stack several subjects in one sheet
        flat = {"subject": name}
        for k, v in res.to_dict().items():
            if k.startswith("_") or k in ("landmarks_ras", "frame_axes_ras", "notes"):
                continue
            if isinstance(v, dict):
                for kk, vv in v.items():
                    flat[f"{k}.{kk}"] = vv
            elif isinstance(v, (list, tuple)):
                for i, vv in enumerate(v):
                    flat[f"{k}[{i}]"] = vv
            else:
                flat[k] = v
        ws2 = wb.create_sheet("Row")
        ws2.append(list(flat.keys()))
        ws2.append(list(flat.values()))
        wb.save(path)

    def result_table(self, res, name):
        table = slicer.mrmlScene.GetFirstNodeByName("VentricleIndices_" + name)
        if table is None:
            table = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLTableNode", "VentricleIndices_" + name)
        table.RemoveAllColumns()
        for title in ("Measure", "Value", "Unit"):
            arr = vtk.vtkStringArray()
            arr.SetName(title)
            table.AddColumn(arr)
        for r in self.result_rows(res):
            i = table.AddEmptyRow()
            for c, v in enumerate(r):
                table.SetCellText(i, c, str(v))
        return table

    def show_ventricle_outline(self, seg_node, seg_ijk):
        """Show only the ventricles as outlines on the slice views (the full
        label map hides the anatomy needed to check the measurement)."""
        from ventricle_indices.core import LV_L, LV_R, ILV_L, ILV_R, V3, V4
        vent = np.where(np.isin(seg_ijk, (LV_L, LV_R, ILV_L, ILV_R, V3, V4)), seg_ijk, 0).astype(np.int16)
        node = slicer.mrmlScene.GetFirstNodeByName(LINE_PREFIX + "ventricles")
        if node is None:
            node = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLLabelMapVolumeNode", LINE_PREFIX + "ventricles")
            node.CreateDefaultDisplayNodes()
        node.CopyOrientation(seg_node)
        node.SetAndObserveTransformNodeID(seg_node.GetTransformNodeID())
        slicer.util.updateVolumeFromArray(node, np.ascontiguousarray(np.transpose(vent, (2, 1, 0))))
        colors = slicer.mrmlScene.GetFirstNodeByName("FreeSurferLabels")
        if colors is not None:
            node.GetDisplayNode().SetAndObserveColorNodeID(colors.GetID())
        slicer.util.setSliceViewerLayers(label=node, labelOpacity=1.0)
        for view in ("Red", "Green", "Yellow"):
            widget = slicer.app.layoutManager().sliceWidget(view)
            if widget is not None:
                widget.mrmlSliceNode().SetUseLabelOutline(True)

    def draw_lines(self, res):
        for n in list(slicer.util.getNodesByClass("vtkMRMLMarkupsLineNode")):
            if n.GetName().startswith(LINE_PREFIX):
                slicer.mrmlScene.RemoveNode(n)
        for key, (p0, p1) in res.landmarks_ras.items():
            label, colour = LINE_STYLE.get(key, (key, (1, 1, 0)))
            node = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLMarkupsLineNode", LINE_PREFIX + key)
            node.AddControlPoint(vtk.vtkVector3d(*p0))
            node.AddControlPoint(vtk.vtkVector3d(*p1))
            node.SetLocked(True)
            d = node.GetDisplayNode()
            d.SetSelectedColor(*colour)
            d.SetColor(*colour)
            d.SetPropertiesLabelVisibility(key in ("evans_frontal_horns", "z_evans_frontal_horn"))
            d.SetPointLabelsVisibility(False)
            node.SetDescription(label)

    def align_views(self, res):
        """Red: axial plane of the EI line; Green: coronal plane of the z-Evans line;
        Yellow: sagittal plane through the EI line centre (septum region)."""
        rot = np.array(res.frame_axes_ras)
        lm = res.landmarks_ras
        c_ei = np.mean(lm["evans_frontal_horns"], axis=0)
        c_z = np.mean(lm.get("z_evans_frontal_horn", lm["evans_frontal_horns"]), axis=0)
        layout = slicer.app.layoutManager()
        for view, orient, pos in (("Red", "Axial", c_ei), ("Green", "Coronal", c_z), ("Yellow", "Sagittal", c_ei)):
            widget = layout.sliceWidget(view)
            if widget is None:
                continue
            sn = widget.mrmlSliceNode()
            getattr(sn, "SetOrientationTo" + orient)()
            m = rot.T @ slicer.util.arrayFromVTKMatrix(sn.GetSliceToRAS())[:3, :3]
            M = sn.GetSliceToRAS()
            for r in range(3):
                for c in range(3):
                    M.SetElement(r, c, float(m[r, c]))
                M.SetElement(r, 3, float(pos[r]))
            sn.UpdateMatrices()
            widget.sliceLogic().FitSliceToAll()
            sn.JumpSliceByCentering(*pos)
