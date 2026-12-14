"""Design guides: find every PAM-adjacent spacer in a genome, then narrow it down.

The page is two stages. The search card runs `find_guides.py` over a GenBank
file and holds the whole result set in memory; the refine card, which stays
locked until that finishes, filters the set and writes what survives to a TSV.
"""

import os
import sys
from io import StringIO

import pandas as pd
from PyQt5.QtCore import Qt, QProcess
from PyQt5.QtGui import QColor
from PyQt5.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QFileDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QProgressDialog,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)
from rich.console import Console

try:
    from assets import theme
except ImportError:  # running this page on its own
    import theme

ASSETS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(ASSETS_DIR)

# Columns whose contents are sequence, and should be painted base by base.
SEQUENCE_COLUMNS = {"spacer", "target", "pam"}

# What each output column means, surfaced as a header tooltip so the schema is
# documented where it is read rather than only in the README.
COLUMN_HELP = {
    "spacer": "The guide sequence as it will be ordered, PAM excluded.",
    "locus_tag": "Locus tag of the gene the target sits in. Empty when intergenic.",
    "gene": "Gene name where the annotation carries one.",
    "feature_types": "Annotated feature types for this locus: CDS, tRNA, rRNA, ncRNA.",
    "chr": "Replicon the target was found on.",
    "pam": "The PAM found next to this target in the genome.",
    "mismatches": "Mismatches between the spacer and this target. 0 is the intended site.",
    "target": "The genomic sequence this spacer aligns to.",
    "tar_start": "Start coordinate of the target on the replicon.",
    "tar_end": "End coordinate of the target on the replicon.",
    "offset": "Distance in bases from the start of the gene to the target.",
    "overlap": "Bases of the target that fall inside the gene body.",
    "sp_dir": "Strand the spacer reads on: F or R.",
    "tar_dir": "Strand the gene reads on: F or R.",
    "sites": "Distinct genomic sites this spacer aligns to within the mismatch tolerance.",
    "genes": "Distinct genes this spacer touches.",
    "intergenic": "Sites for this spacer that fall outside any gene.",
}


class PreviewFileDialog(QFileDialog):
    """A file picker that shows the head of the file beside the listing, because
    telling two GenBank assemblies apart by filename alone is guesswork."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setOption(QFileDialog.DontUseNativeDialog, True)
        self.setViewMode(QFileDialog.Detail)

        self.preview = QTextEdit(self)
        self.preview.setReadOnly(True)
        self.preview.setMinimumWidth(420)
        self.preview.setFont(theme.mono_font(9))
        self.preview.setStyleSheet(
            f"QTextEdit {{ background-color: {theme.WELL};"
            f" border: 1px solid {theme.HAIRLINE}; padding: 10px;"
            f" color: {theme.TEXT}; }}"
        )

        layout = self.layout()
        layout.addWidget(self.preview, 0, 3, layout.rowCount(), 1)
        self.resize(1180, 680)
        self.currentChanged.connect(self.show_preview)

    def show_preview(self, path):
        if not os.path.isfile(path):
            self.preview.clear()
            return
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as f:
                self.preview.setPlainText("".join(f.readlines()[:60]))
        except Exception as e:
            self.preview.setPlainText(f"This file cannot be previewed.\n\n{e}")


class FindGuidesGUI(QWidget):
    PRESETS = {
        "spCas9": {
            "label": "S. pyogenes Cas9",
            "note": "NGG PAM, 20 nt spacer, PAM downstream. Runs the Cas9 path, "
            "which reports spacers in the orientation you order them in.",
            "pam": "NGG",
            "length": "20",
            "mismatches": "3",
            "direction": "downstream",
            "regulatory": "0",
        },
        "cas12a": {
            "label": "Cas12a",
            "note": "TTTV PAM, 24 nt spacer, PAM upstream. V excludes TTTT, which "
            "Cas12a does not cut.",
            "pam": "TTTV",
            "length": "24",
            "mismatches": "3",
            "direction": "upstream",
            "regulatory": "0",
        },
        "custom": {
            "label": "Custom",
            "note": "Any IUPAC PAM, either side of the spacer. Degenerate codes "
            "expand to the bases they stand for: V is A, C or G.",
        },
    }

    def __init__(self):
        super().__init__()
        self.process = None
        self.all_data = None
        self.current_filtered_data = None
        self.stdout_buffer = StringIO()
        self.headers = []
        self.current_display_limit = 1000
        self.preset = "spCas9"
        self.console = Console(file=sys.stderr)
        self.initUI()
        self.apply_preset("spCas9")

    # ---------------------------------------------------------------- layout

    def initUI(self):
        page = QVBoxLayout(self)
        page.setContentsMargins(0, 0, 0, 0)
        page.setSpacing(0)
        page.addWidget(
            theme.page_header(
                "Design guides",
                "Find every spacer in a genome that sits next to your PAM, then keep "
                "the ones that hit a single site and land where you want them in a gene.",
            )
        )

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        body = QWidget()
        self.body_layout = QVBoxLayout(body)
        self.body_layout.setContentsMargins(28, 22, 28, 28)
        self.body_layout.setSpacing(16)

        self.body_layout.addWidget(self.build_search_card())
        self.body_layout.addWidget(self.build_filter_card())
        self.body_layout.addWidget(self.build_results_card(), 1)

        scroll.setWidget(body)
        page.addWidget(scroll, 1)

    def build_search_card(self):
        card = theme.Card(
            "Search the genome",
            "Pick an annotated GenBank assembly. Circular replicons are read from "
            "the file, and targets that wrap the origin keep their coordinates.",
            step=1,
        )

        genome_row = QHBoxLayout()
        genome_row.setSpacing(8)
        self.genome_file_edit = QLineEdit()
        self.genome_file_edit.setPlaceholderText("No genome selected")
        browse = QPushButton("Browse")
        browse.clicked.connect(self.browse_genome_file)
        genome_row.addWidget(theme.field_label("Genome"), 0)
        genome_row.addWidget(self.genome_file_edit, 1)
        genome_row.addWidget(browse, 0)
        card.add(genome_row)

        preset_row = QHBoxLayout()
        preset_row.setSpacing(8)
        preset_row.addWidget(theme.field_label("Nuclease"), 0)
        self.preset_buttons = {}
        for key, spec in self.PRESETS.items():
            button = QPushButton(spec["label"])
            button.setCheckable(True)
            button.setCursor(Qt.PointingHandCursor)
            button.clicked.connect(lambda _, k=key: self.apply_preset(k))
            self.preset_buttons[key] = button
            preset_row.addWidget(button)
        preset_row.addStretch()
        card.add(preset_row)

        self.preset_note = QLabel("")
        self.preset_note.setObjectName("CardNote")
        self.preset_note.setWordWrap(True)
        card.add(self.preset_note)

        card.add(theme.divider())

        grid = QGridLayout()
        grid.setHorizontalSpacing(18)
        grid.setVerticalSpacing(6)

        self.pam_edit = QLineEdit("NGG")
        self.pam_edit.setProperty("mono", "true")
        self.barcode_edit = QLineEdit("20")
        self.mismatches_combo = QComboBox()
        self.mismatches_combo.addItems(["0", "1", "2", "3"])
        self.mismatches_combo.setCurrentText("3")
        self.pam_direction_combo = QComboBox()
        self.pam_direction_combo.addItems(["downstream", "upstream"])
        self.regulatory_edit = QLineEdit("0")

        fields = [
            ("PAM", self.pam_edit, "IUPAC codes allowed"),
            ("Spacer length", self.barcode_edit, "bases"),
            ("Off-target tolerance", self.mismatches_combo, "mismatches searched"),
            ("PAM position", self.pam_direction_combo, "relative to spacer"),
            ("Regulatory window", self.regulatory_edit, "bases upstream of a gene"),
        ]
        for column, (label, widget, hint) in enumerate(fields):
            grid.addWidget(theme.field_label(label), 0, column)
            grid.addWidget(widget, 1, column)
            hint_label = QLabel(hint)
            hint_label.setObjectName("CardNote")
            grid.addWidget(hint_label, 2, column)
            grid.setColumnStretch(column, 1)
        card.add(grid)

        run_row = QHBoxLayout()
        run_row.setSpacing(12)
        self.run_button = QPushButton("Find guides")
        self.run_button.setProperty("variant", "primary")
        self.run_button.setCursor(Qt.PointingHandCursor)
        self.run_button.clicked.connect(self.run_script)
        run_row.addWidget(self.run_button)

        self.run_separator = theme.readout_separator()
        self.run_separator.hide()
        run_row.addWidget(self.run_separator)

        self.found_chip = theme.Readout("", "")
        self.found_chip.hide()
        run_row.addWidget(self.found_chip)
        run_row.addSpacing(8)
        self.genome_chip = theme.Readout("", "")
        self.genome_chip.hide()
        run_row.addWidget(self.genome_chip)
        run_row.addStretch()
        card.add(run_row)

        self.search_card = card
        return card

    def build_filter_card(self):
        card = theme.Card(
            "Refine the set",
            "Available once a search finishes.",
            step=2,
        )
        card.setEnabled(False)

        checks = QHBoxLayout()
        checks.setSpacing(20)
        self.offtarget_filter = QCheckBox("Single site in the genome")
        self.no_overlapping_genes_filter = QCheckBox("Touches one gene only")
        self.no_overlapping_guides_filter = QCheckBox("No overlapping guides")
        for box in (
            self.offtarget_filter,
            self.no_overlapping_genes_filter,
            self.no_overlapping_guides_filter,
        ):
            checks.addWidget(box)
        checks.addStretch()
        card.add(checks)

        card.add(theme.divider())

        grid = QGridLayout()
        grid.setHorizontalSpacing(22)
        grid.setVerticalSpacing(8)

        self.orientation_filter_combo = QComboBox()
        self.orientation_filter_combo.addItems(
            ["Either strand", "Same strand as the gene", "Opposite strand to the gene"]
        )
        grid.addWidget(theme.field_label("Spacer strand"), 0, 0)
        grid.addWidget(self.orientation_filter_combo, 1, 0)

        per_gene = QHBoxLayout()
        per_gene.setSpacing(8)
        self.guides_per_gene = QSpinBox()
        self.guides_per_gene.setRange(0, 100)
        self.guides_per_gene.setValue(0)
        self.guides_per_gene.setSpecialValueText("all")
        self.guides_per_gene.setFixedWidth(78)
        self.guide_selection_method = QComboBox()
        self.guide_selection_method.addItems(
            ["first in the gene", "last in the gene", "spread evenly", "at random"]
        )
        per_gene.addWidget(self.guides_per_gene)
        per_gene.addWidget(self.guide_selection_method, 1)
        grid.addWidget(theme.field_label("Guides per gene"), 0, 1)
        grid.addLayout(per_gene, 1, 1)

        self.min_overlap = QSpinBox()
        self.max_overlap = QSpinBox()
        for box in (self.min_overlap, self.max_overlap):
            box.setRange(0, 60)
        self.max_overlap.setValue(20)
        self.no_min_overlap = QCheckBox("any")
        self.no_min_overlap.stateChanged.connect(
            lambda state: self.min_overlap.setEnabled(not state)
        )
        self.no_max_overlap = QCheckBox("any")
        self.no_max_overlap.stateChanged.connect(
            lambda state: self.max_overlap.setEnabled(not state)
        )
        grid.addWidget(theme.field_label("Bases inside the gene"), 2, 0)
        grid.addLayout(
            self._range_row(
                self.min_overlap, self.no_min_overlap, self.max_overlap, self.no_max_overlap
            ),
            3,
            0,
        )

        self.min_offset = QSpinBox()
        self.max_offset = QSpinBox()
        for box in (self.min_offset, self.max_offset):
            box.setRange(-999999, 999999)
        self.no_min_offset = QCheckBox("any")
        self.no_min_offset.stateChanged.connect(
            lambda state: self.min_offset.setEnabled(not state)
        )
        self.no_max_offset = QCheckBox("any")
        self.no_max_offset.stateChanged.connect(
            lambda state: self.max_offset.setEnabled(not state)
        )
        grid.addWidget(theme.field_label("Distance into the gene"), 2, 1)
        grid.addLayout(
            self._range_row(
                self.min_offset, self.no_min_offset, self.max_offset, self.no_max_offset
            ),
            3,
            1,
        )

        grid.setColumnStretch(0, 1)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(2, 2)
        card.add(grid)

        actions = QHBoxLayout()
        actions.setSpacing(12)
        self.apply_filters_btn = QPushButton("Apply filters")
        self.apply_filters_btn.setProperty("variant", "primary")
        self.apply_filters_btn.setCursor(Qt.PointingHandCursor)
        self.apply_filters_btn.clicked.connect(self.apply_filters)
        actions.addWidget(self.apply_filters_btn)

        self.save_button = QPushButton("Save as TSV")
        self.save_button.setCursor(Qt.PointingHandCursor)
        self.save_button.clicked.connect(self.save_filtered_data)
        actions.addWidget(self.save_button)

        self.filter_separator = theme.readout_separator()
        self.filter_separator.hide()
        actions.addWidget(self.filter_separator)

        self.kept_meter = theme.PercentMeter()
        self.kept_meter.hide()
        actions.addWidget(self.kept_meter)
        actions.addStretch()
        card.add(actions)

        self.filter_card = card
        return card

    def _range_row(self, low, low_off, high, high_off):
        """A from/to pair, each half able to opt out of the limit entirely."""
        row = QHBoxLayout()
        row.setSpacing(6)
        for box in (low, high):
            box.setFixedWidth(82)
        row.addWidget(low)
        row.addWidget(low_off)
        to = QLabel("to")
        to.setObjectName("FieldLabel")
        row.addWidget(to)
        row.addWidget(high)
        row.addWidget(high_off)
        row.addStretch()
        return row

    def build_results_card(self):
        card = theme.Card("Guides", "")
        card.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        card.add_header_widget(theme.sequence_legend())

        self.table = QTableWidget()
        self.table.setMinimumHeight(360)
        self.table.setAlternatingRowColors(False)
        self.table.setShowGrid(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setWordWrap(False)
        self.table.verticalHeader().setDefaultSectionSize(22)
        self.table.verticalHeader().setSectionResizeMode(QHeaderView.Fixed)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setHighlightSections(False)
        self.table.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        card.add(self.table, 1)

        footer = QHBoxLayout()
        footer.setSpacing(10)
        self.load_more_btn = QPushButton("Load more")
        self.load_more_btn.clicked.connect(self.load_more_data)
        self.load_more_btn.hide()
        self.load_all_btn = QPushButton("Load all")
        self.load_all_btn.clicked.connect(self.load_all_data)
        self.load_all_btn.hide()
        footer.addWidget(self.load_more_btn)
        footer.addWidget(self.load_all_btn)
        footer.addStretch()
        self.showing_label = QLabel("Run a search to see guides here.")
        self.showing_label.setObjectName("CardNote")
        footer.addWidget(self.showing_label)
        card.add(footer)

        self.results_card = card
        return card

    # --------------------------------------------------------------- presets

    def apply_preset(self, key):
        self.preset = key
        spec = self.PRESETS[key]
        for name, button in self.preset_buttons.items():
            button.setChecked(name == key)
        self.preset_note.setText(spec["note"])

        locked = key != "custom"
        if locked:
            self.pam_edit.setText(spec["pam"])
            self.barcode_edit.setText(spec["length"])
            self.mismatches_combo.setCurrentText(spec["mismatches"])
            self.pam_direction_combo.setCurrentText(spec["direction"])
            self.regulatory_edit.setText(spec["regulatory"])

        for widget in (
            self.pam_edit,
            self.barcode_edit,
            self.pam_direction_combo,
        ):
            widget.setEnabled(not locked)

    # ------------------------------------------------------------- the search

    def browse_genome_file(self):
        dialog = PreviewFileDialog(self)
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setNameFilters(
            ["GenBank files (*.gb *.gbk *.gbff)", "All files (*)"]
        )
        sequences = os.path.join(REPO_ROOT, "sequences")
        if os.path.isdir(sequences):
            dialog.setDirectory(sequences)
        if dialog.exec_():
            chosen = dialog.selectedFiles()
            if chosen:
                self.genome_file_edit.setText(chosen[0])

    def run_script(self):
        genome_file = self.genome_file_edit.text().strip()
        if not genome_file:
            QMessageBox.warning(
                self, "No genome selected", "Choose a GenBank file to search."
            )
            return
        if not os.path.exists(genome_file):
            QMessageBox.warning(
                self, "Genome not found", f"There is no file at:\n{genome_file}"
            )
            return

        pam = self.pam_edit.text().strip().upper()
        barcode_length = self.barcode_edit.text().strip()
        if not pam or not barcode_length:
            QMessageBox.warning(
                self, "Missing settings", "A PAM and a spacer length are both required."
            )
            return

        self.table.setRowCount(0)
        self.stdout_buffer = StringIO()

        if self.preset == "spCas9":
            script_path = os.path.join(ASSETS_DIR, "find_guides_spy.py")
            args = [
                "--genome-file", genome_file,
                "--pam", "NGG",
                "--pam-direction", "downstream",
                "--barcode-length", "20",
            ]
        else:
            script_path = os.path.join(ASSETS_DIR, "find_guides.py")
            args = [
                "--genome-file", genome_file,
                "--pam", pam,
                "--barcode-length", barcode_length,
                "--mismatches", self.mismatches_combo.currentText().strip(),
                "--pam-direction", self.pam_direction_combo.currentText(),
                "--regulatory", self.regulatory_edit.text().strip() or "0",
            ]

        self.progress = QProgressDialog(
            f"Searching {os.path.basename(genome_file)} for {pam} sites…",
            "Cancel",
            0,
            0,
            self,
        )
        self.progress.setWindowTitle("Designing guides")
        self.progress.setWindowModality(Qt.WindowModal)
        self.progress.setMinimumDuration(0)
        self.progress.canceled.connect(self.cancel_process)
        self.progress.show()

        self.run_button.setEnabled(False)
        self.found_chip.setText("Searching…")
        self.found_chip.setTone("accent")

        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.SeparateChannels)
        self.process.setWorkingDirectory(REPO_ROOT)
        self.process.readyReadStandardOutput.connect(self.handle_stdout)
        self.process.readyReadStandardError.connect(self.handle_stderr)
        self.process.finished.connect(self.process_finished)
        self.process.start(sys.executable, [script_path] + args)

    def handle_stdout(self):
        self.stdout_buffer.write(
            self.process.readAllStandardOutput().data().decode("utf-8")
        )

    def handle_stderr(self):
        stderr = self.process.readAllStandardError().data().decode("utf-8")
        if stderr:
            self.console.print(stderr, end="")

    def cancel_process(self):
        if self.process and self.process.state() != QProcess.NotRunning:
            self.process.kill()

    def process_finished(self, exit_code=0, exit_status=None):
        self.progress.close()
        self.run_button.setEnabled(True)

        self.stdout_buffer.seek(0)
        try:
            self.all_data = pd.read_csv(self.stdout_buffer, sep="\t", low_memory=False)
        except Exception as e:
            self.found_chip.setValue("", "Search failed")
            self.found_chip.setTone("caution")
            QMessageBox.critical(
                self,
                "No guides returned",
                "The search produced no readable output. The console holds the "
                f"details.\n\n{e}",
            )
            return
        finally:
            self.stdout_buffer.close()

        if self.all_data.empty:
            self.found_chip.setValue("", "No guides found")
            self.found_chip.setTone("caution")
            QMessageBox.information(
                self,
                "No guides found",
                "Nothing in this genome matches that PAM and spacer length.",
            )
            return

        sort_keys = [k for k in ("chr", "locus_tag", "offset") if k in self.all_data]
        if sort_keys:
            self.all_data = self.all_data.sort_values(sort_keys)

        self.headers = list(self.all_data.columns)
        self.prepare_table()

        if "offset" in self.all_data:
            self.max_offset.setValue(int(self.all_data["offset"].max()))
        if "overlap" in self.all_data:
            span = int(self.all_data["overlap"].max())
            self.min_overlap.setRange(0, span)
            self.max_overlap.setRange(0, span)
            self.min_overlap.setValue(span)
            self.max_overlap.setValue(span)

        self.current_filtered_data = None
        self.current_display_limit = 1000
        self.update_table_with_data(self.all_data.head(self.current_display_limit))
        self.update_footer(self.all_data)

        genes = (
            self.all_data["locus_tag"].nunique()
            if "locus_tag" in self.all_data
            else 0
        )
        self.run_separator.show()
        self.found_chip.show()
        self.found_chip.setValue(f"{len(self.all_data):,}", "guides found")
        self.found_chip.setTone("neutral")
        self.genome_chip.setValue(f"{genes:,}", "genes targeted")
        self.genome_chip.show()

        self.filter_card.setEnabled(True)
        self.filter_card.set_note(
            "Every filter runs against the full result set, not what is on screen."
        )
        self.results_card.title_label.setText("Guides")

    # ---------------------------------------------------------------- filters

    def apply_filters(self):
        if self.all_data is None:
            return

        progress = QProgressDialog("Filtering guides…", "Cancel", 0, 100, self)
        progress.setWindowTitle("Refining")
        progress.setWindowModality(Qt.WindowModal)
        progress.setMinimumDuration(0)
        progress.setValue(0)

        data = self.all_data.copy()

        strand = self.orientation_filter_combo.currentText()
        if strand.startswith("Same"):
            data = data[data["sp_dir"] == data["tar_dir"]]
        elif strand.startswith("Opposite"):
            data = data[data["sp_dir"] != data["tar_dir"]]
        progress.setValue(20)

        if self.offtarget_filter.isChecked():
            data = data[data["sites"] == 1]
        if self.no_overlapping_genes_filter.isChecked():
            data = data[data["genes"] <= 1]
        progress.setValue(35)

        if not self.no_min_overlap.isChecked():
            data = data[data["overlap"] >= self.min_overlap.value()]
        if not self.no_max_overlap.isChecked():
            data = data[data["overlap"] <= self.max_overlap.value()]
        if not self.no_min_offset.isChecked():
            data = data[data["offset"] >= self.min_offset.value()]
        if not self.no_max_offset.isChecked():
            data = data[data["offset"] <= self.max_offset.value()]
        progress.setValue(55)

        if self.no_overlapping_guides_filter.isChecked() and not data.empty:
            progress.setLabelText("Removing guides that overlap each other…")
            try:
                guide_length = int(self.barcode_edit.text().strip())
            except ValueError:
                guide_length = 20
            keep = []
            for _, group in data.groupby("locus_tag"):
                reach = float("-inf")
                for _, guide in group.sort_values("offset").iterrows():
                    if guide["offset"] >= reach:
                        keep.append(guide)
                        reach = guide["offset"] + guide_length
            data = pd.DataFrame(keep) if keep else data.iloc[0:0]
            if progress.wasCanceled():
                progress.close()
                return
        progress.setValue(80)

        limit = self.guides_per_gene.value()
        if limit > 0 and not data.empty:
            progress.setLabelText("Choosing guides per gene…")
            method = self.guide_selection_method.currentText()
            chosen = []
            for _, group in data.groupby("locus_tag"):
                if method.startswith("first"):
                    chosen.append(group.head(limit))
                elif method.startswith("last"):
                    chosen.append(group.tail(limit))
                elif method.startswith("at random"):
                    chosen.append(
                        group.sample(n=limit) if len(group) >= limit else group
                    )
                else:
                    if len(group) >= limit:
                        step = len(group) / limit
                        chosen.append(group.iloc[[int(i * step) for i in range(limit)]])
                    else:
                        chosen.append(group)
            data = pd.concat(chosen) if chosen else data
        progress.setValue(95)

        sort_keys = [k for k in ("chr", "locus_tag", "offset") if k in data]
        if sort_keys and not data.empty:
            data = data.sort_values(sort_keys)

        self.current_filtered_data = data
        self.current_display_limit = 1000
        self.update_table_with_data(data.head(self.current_display_limit))
        self.update_footer(data)
        progress.setValue(100)
        progress.close()

        self.filter_separator.show()
        self.kept_meter.show()
        self.kept_meter.setReading(len(data), len(self.all_data))
        genes = data["locus_tag"].nunique() if "locus_tag" in data else 0
        self.results_card.title_label.setText(f"Guides for {genes:,} genes")

    # ----------------------------------------------------------------- table

    def prepare_table(self):
        self.table.clear()
        self.table.setColumnCount(len(self.headers))
        self.table.setHorizontalHeaderLabels(self.headers)
        for column, name in enumerate(self.headers):
            item = self.table.horizontalHeaderItem(column)
            if item is not None and name in COLUMN_HELP:
                item.setToolTip(COLUMN_HELP[name])

        sequence_columns = [
            index
            for index, name in enumerate(self.headers)
            if name in SEQUENCE_COLUMNS
        ]
        self.table.setItemDelegate(theme.SequenceDelegate(sequence_columns, self.table))

    def update_table_with_data(self, data):
        self.table.setRowCount(len(data))
        band = QColor("#F5F8FC")
        plain = QColor(theme.PAPER)
        muted = QColor(theme.TEXT_FAINT)

        current_locus = None
        shade = False
        for row_index, (_, row) in enumerate(data.iterrows()):
            locus = row.get("locus_tag")
            if locus != current_locus:
                current_locus = locus
                shade = not shade
            colour = band if shade else plain

            for column, name in enumerate(self.headers):
                value = row[name]
                text = "" if pd.isna(value) else str(value)
                item = QTableWidgetItem(text)
                item.setBackground(colour)
                if name in ("chr", "feature_types", "sp_dir", "tar_dir"):
                    item.setForeground(muted)
                if name not in SEQUENCE_COLUMNS and text and text.lstrip("-").isdigit():
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                else:
                    item.setTextAlignment(Qt.AlignLeft | Qt.AlignVCenter)
                self.table.setItem(row_index, column, item)

        self.table.resizeColumnsToContents()

    def append_rows(self, new_data):
        start = self.table.rowCount()
        self.table.setRowCount(start + len(new_data))
        band = QColor("#F5F8FC")
        plain = QColor(theme.PAPER)
        muted = QColor(theme.TEXT_FAINT)

        current_locus = None
        shade = bool(start % 2)
        for offset, (_, row) in enumerate(new_data.iterrows()):
            locus = row.get("locus_tag")
            if locus != current_locus:
                current_locus = locus
                shade = not shade
            colour = band if shade else plain
            for column, name in enumerate(self.headers):
                value = row[name]
                text = "" if pd.isna(value) else str(value)
                item = QTableWidgetItem(text)
                item.setBackground(colour)
                if name in ("chr", "feature_types", "sp_dir", "tar_dir"):
                    item.setForeground(muted)
                if name not in SEQUENCE_COLUMNS and text and text.lstrip("-").isdigit():
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(start + offset, column, item)

    def source_data(self):
        return (
            self.current_filtered_data
            if self.current_filtered_data is not None
            else self.all_data
        )

    def update_footer(self, data):
        shown = min(self.current_display_limit, len(data))
        remaining = len(data) - shown
        self.showing_label.setText(f"Showing {shown:,} of {len(data):,}")
        self.load_more_btn.setVisible(remaining > 0)
        self.load_all_btn.setVisible(remaining > 0)
        if remaining > 0:
            self.load_more_btn.setText(f"Load {min(shown, remaining):,} more")
            self.load_all_btn.setText(f"Load all {remaining:,}")

    def load_more_data(self):
        data = self.source_data()
        if data is None:
            return
        previous = self.current_display_limit
        self.current_display_limit = min(previous * 2, len(data))
        self.append_rows(data.iloc[previous : self.current_display_limit])
        self.update_footer(data)

    def load_all_data(self):
        data = self.source_data()
        if data is None or len(data) <= self.current_display_limit:
            return
        progress = QProgressDialog("Loading every guide…", None, 0, 0, self)
        progress.setWindowModality(Qt.WindowModal)
        progress.show()
        self.append_rows(data.iloc[self.current_display_limit :])
        self.current_display_limit = len(data)
        self.update_footer(data)
        progress.close()

    # ------------------------------------------------------------------ save

    def save_filtered_data(self):
        data = self.source_data()
        if data is None:
            QMessageBox.warning(self, "Nothing to save", "Run a search first.")
            return

        fname, _ = QFileDialog.getSaveFileName(
            self,
            "Save guides",
            os.path.join(REPO_ROOT, "guides.tsv"),
            "Tab-separated values (*.tsv)",
        )
        if not fname:
            return
        data.to_csv(fname, sep="\t", index=False)
        QMessageBox.information(
            self, "Guides saved", f"{len(data):,} guides written to\n{fname}"
        )


def main():
    from PyQt5.QtWidgets import QApplication

    app = QApplication(sys.argv)
    theme.apply_theme(app)
    gui = FindGuidesGUI()
    gui.resize(1280, 860)
    gui.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
