"""Tune activity: build a knockdown series out of guides you already have.

A perfect-match CRISPRi guide gives one level of repression. Substituting a
single base in the spacer weakens the interaction by a predictable amount, so a
set of variants chosen across the predicted range turns one gene into a dose
series. This page generates those variants with `mismatch.py` and then, if you
ask it to, realigns them against the genome to drop any that gained a second
site.
"""

import os
import subprocess
import sys
import tempfile
from io import StringIO

import pandas as pd
from Bio.Seq import Seq
from PyQt5.QtCore import Qt, QProcess
from PyQt5.QtGui import QColor
from PyQt5.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QFileDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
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
from rich.box import DOUBLE_EDGE
from rich.console import Console
from rich.table import Table

try:
    from assets import theme
    from assets.find_guides_gui import PreviewFileDialog
except ImportError:  # running this page on its own
    import theme
    from find_guides_gui import PreviewFileDialog

ASSETS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(ASSETS_DIR)

SEQUENCE_COLUMNS = {"spacer", "target", "pam"}


class MismatchDesignerGUI(QWidget):
    def __init__(self):
        super().__init__()
        self.generated_mismatches = None
        self.default_params_file = os.path.join(ASSETS_DIR, "mismatch_parameters.csv")
        self.process = None
        self.console = Console(file=sys.stderr)
        self.initUI()

    # ---------------------------------------------------------------- layout

    def initUI(self):
        self.setWindowTitle("Tune activity")
        page = QVBoxLayout(self)
        page.setContentsMargins(0, 0, 0, 0)
        page.setSpacing(0)
        page.addWidget(
            theme.page_header(
                "Tune activity",
                "Turn perfect-match guides into a graded series. One substituted base "
                "sets how much repression a guide gives, and the weights predict how "
                "much each substitution costs.",
            )
        )

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(28, 22, 28, 28)
        layout.setSpacing(16)

        layout.addWidget(self.build_input_card())
        layout.addWidget(self.build_offtarget_card())
        layout.addWidget(self.build_results_card(), 1)

        scroll.setWidget(body)
        page.addWidget(scroll, 1)

    def build_input_card(self):
        card = theme.Card(
            "Choose guides to vary",
            "Takes a TSV from Design guides. Only perfect matches are varied, since "
            "a variant of an imperfect guide has no defined activity.",
            step=1,
        )

        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(8)

        self.file_input = QLineEdit()
        self.file_input.setPlaceholderText("Guides TSV")
        browse_btn = QPushButton("Browse")
        browse_btn.clicked.connect(self.browse_file)
        grid.addWidget(theme.field_label("Guides"), 0, 0)
        grid.addWidget(self.file_input, 0, 1)
        grid.addWidget(browse_btn, 0, 2)

        self.params_input = QLineEdit()
        if os.path.exists(self.default_params_file):
            self.params_input.setText(self.default_params_file)
        params_btn = QPushButton("Browse")
        params_btn.clicked.connect(self.browse_params)
        grid.addWidget(theme.field_label("Activity weights"), 1, 0)
        grid.addWidget(self.params_input, 1, 1)
        grid.addWidget(params_btn, 1, 2)

        self.genes_file_input = QLineEdit()
        self.genes_file_input.setPlaceholderText("Optional: a file of gene names")
        genes_browse_btn = QPushButton("Browse")
        genes_browse_btn.clicked.connect(self.load_genes_with_preview)
        grid.addWidget(theme.field_label("Target genes"), 2, 0)
        grid.addWidget(self.genes_file_input, 2, 1)
        grid.addWidget(genes_browse_btn, 2, 2)
        grid.setColumnStretch(1, 1)
        card.add(grid)

        self.genes_input = QTextEdit()
        self.genes_input.setPlaceholderText(
            "One locus tag or gene name per line, for example\nZMO1_ZMO0001\nZMO1_ZMO0038"
        )
        self.genes_input.setProperty("mono", "true")
        self.genes_input.setFixedHeight(96)
        card.add(self.genes_input)

        controls = QHBoxLayout()
        controls.setSpacing(18)

        variants_box = QVBoxLayout()
        variants_box.setSpacing(4)
        variants_box.addWidget(theme.field_label("Variants per guide"))
        self.num_variants = QSpinBox()
        self.num_variants.setRange(1, 100)
        self.num_variants.setValue(20)
        variants_box.addWidget(self.num_variants)
        controls.addLayout(variants_box)

        guides_box = QVBoxLayout()
        guides_box.setSpacing(4)
        guides_box.addWidget(theme.field_label("Guides per gene"))
        self.guides_per_gene = QSpinBox()
        self.guides_per_gene.setRange(1, 10)
        self.guides_per_gene.setValue(2)
        guides_box.addWidget(self.guides_per_gene)
        controls.addLayout(guides_box)

        button_box = QVBoxLayout()
        button_box.setSpacing(4)
        button_box.addWidget(QLabel(" "))
        self.generate_btn = QPushButton("Generate variants")
        self.generate_btn.setProperty("variant", "primary")
        self.generate_btn.setCursor(Qt.PointingHandCursor)
        self.generate_btn.clicked.connect(self.generate_mismatches)
        button_box.addWidget(self.generate_btn)
        controls.addLayout(button_box)

        chip_box = QVBoxLayout()
        chip_box.setSpacing(4)
        chip_box.addWidget(QLabel(" "))
        self.generated_chip = theme.Readout("", "")
        self.generated_chip.hide()
        chip_box.addWidget(self.generated_chip)
        controls.addLayout(chip_box)

        controls.addStretch()
        card.add(controls)
        return card

    def build_offtarget_card(self):
        card = theme.Card(
            "Check the variants against the genome",
            "Available once variants exist.",
            step=2,
        )
        card.setEnabled(False)

        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(8)

        self.genome_input = QLineEdit()
        self.genome_input.setPlaceholderText("GenBank file the guides came from")
        self.browse_genome_btn = QPushButton("Browse")
        self.browse_genome_btn.clicked.connect(self.browse_genome_file)
        grid.addWidget(theme.field_label("Genome"), 0, 0)
        grid.addWidget(self.genome_input, 0, 1, 1, 3)
        grid.addWidget(self.browse_genome_btn, 0, 4)

        self.pam_edit = QLineEdit("NGG")
        self.pam_edit.setProperty("mono", "true")
        self.mismatches_combo = QComboBox()
        self.mismatches_combo.addItems(["0", "1", "2", "3"])
        self.mismatches_combo.setCurrentText("3")
        self.pam_direction_combo = QComboBox()
        self.pam_direction_combo.addItems(["downstream", "upstream"])

        grid.addWidget(theme.field_label("PAM"), 1, 0)
        grid.addWidget(self.pam_edit, 2, 0)
        grid.addWidget(theme.field_label("Off-target tolerance"), 1, 1)
        grid.addWidget(self.mismatches_combo, 2, 1)
        grid.addWidget(theme.field_label("PAM position"), 1, 2)
        grid.addWidget(self.pam_direction_combo, 2, 2)
        grid.setColumnStretch(3, 1)
        card.add(grid)

        actions = QHBoxLayout()
        actions.setSpacing(12)
        self.check_offtargets_btn = QPushButton("Drop variants with off-targets")
        self.check_offtargets_btn.setProperty("variant", "primary")
        self.check_offtargets_btn.setCursor(Qt.PointingHandCursor)
        self.check_offtargets_btn.clicked.connect(self.check_offtargets)
        actions.addWidget(self.check_offtargets_btn)

        self.save_btn = QPushButton("Save as TSV")
        self.save_btn.setEnabled(False)
        self.save_btn.setCursor(Qt.PointingHandCursor)
        self.save_btn.clicked.connect(self.save_mismatches)
        actions.addWidget(self.save_btn)

        self.kept_meter = theme.PercentMeter()
        self.kept_meter.hide()
        actions.addWidget(self.kept_meter)
        actions.addStretch()
        card.add(actions)

        self.offtarget_card = card
        return card

    def build_results_card(self):
        card = theme.Card(
            "Variants",
            "The substituted base is marked in each spacer. A lower predicted "
            "activity means weaker repression.",
        )
        card.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        card.add_header_widget(theme.sequence_legend())

        self.table = QTableWidget()
        self.table.setMinimumHeight(340)
        self.table.setShowGrid(False)
        self.table.setAlternatingRowColors(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(22)
        self.table.horizontalHeader().setHighlightSections(False)
        self.table.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        card.add(self.table, 1)
        return card

    # ------------------------------------------------------------ file pickers

    def browse_file(self):
        dialog = PreviewFileDialog(self)
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setNameFilters(["Tab-separated values (*.tsv)", "All files (*)"])
        dialog.setDirectory(REPO_ROOT)
        if dialog.exec_():
            chosen = dialog.selectedFiles()
            if chosen:
                self.file_input.setText(chosen[0])

    def browse_params(self):
        start_dir = os.path.dirname(self.params_input.text()) or ASSETS_DIR
        fname, _ = QFileDialog.getOpenFileName(
            self, "Open activity weights", start_dir, "CSV files (*.csv)"
        )
        if fname:
            self.params_input.setText(fname)

    def load_genes_with_preview(self):
        dialog = PreviewFileDialog(self)
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setNameFilters(["Text files (*.txt)", "All files (*)"])
        if dialog.exec_():
            chosen = dialog.selectedFiles()
            if chosen:
                try:
                    with open(chosen[0], "r", encoding="utf-8") as f:
                        self.genes_input.setPlainText(f.read().strip())
                    self.genes_file_input.setText(chosen[0])
                except Exception as e:
                    QMessageBox.warning(self, "File not read", str(e))

    def browse_genome_file(self):
        dialog = PreviewFileDialog(self)
        dialog.setFileMode(QFileDialog.ExistingFile)
        dialog.setNameFilters(["GenBank files (*.gb *.gbk *.gbff)", "All files (*)"])
        sequences = os.path.join(REPO_ROOT, "sequences")
        if os.path.isdir(sequences):
            dialog.setDirectory(sequences)
        if dialog.exec_():
            chosen = dialog.selectedFiles()
            if chosen:
                self.genome_input.setText(chosen[0])

    # -------------------------------------------------------------- generate

    def generate_mismatches(self):
        if not (
            self.file_input.text()
            and self.params_input.text()
            and self.genes_input.toPlainText().strip()
        ):
            QMessageBox.warning(
                self,
                "Missing input",
                "A guides file, a weights file and at least one gene are all required.",
            )
            return

        progress = None
        try:
            data = pd.read_csv(self.file_input.text(), sep="\t", low_memory=False)
            genes = [
                g.strip() for g in self.genes_input.toPlainText().split("\n") if g.strip()
            ]

            progress = QProgressDialog(
                "Selecting guides…", "Cancel", 0, len(genes), self
            )
            progress.setWindowTitle("Generating variants")
            progress.setWindowModality(Qt.WindowModal)
            progress.setMinimumDuration(0)
            progress.setValue(0)

            selected = []
            for index, gene in enumerate(genes):
                if progress.wasCanceled():
                    return
                matches = data[
                    (
                        data["locus_tag"].astype(str).str.contains(gene, na=False)
                        | data["gene"].astype(str).str.contains(gene, na=False)
                    )
                    & (data["mismatches"] == 0)
                ].sort_values("offset")
                selected.append(matches.head(self.guides_per_gene.value()))
                progress.setValue(index + 1)

            selected = pd.concat(selected) if selected else data.iloc[0:0]
            if selected.empty:
                raise ValueError(
                    "None of those genes matched a perfect-match guide in this file."
                )

            progress.setLabelText("Scoring substitutions…")
            progress.setRange(0, 0)

            with tempfile.NamedTemporaryFile(
                mode="w", suffix=".tsv", delete=False
            ) as tmp_file:
                selected.to_csv(tmp_file.name, sep="\t", index=False)
                tmp_path = tmp_file.name

            try:
                with open(tmp_path) as stdin_file:
                    result = subprocess.run(
                        [
                            sys.executable,
                            os.path.join(ASSETS_DIR, "mismatch.py"),
                            "--parameters_file",
                            self.params_input.text(),
                            "--num_variants",
                            str(self.num_variants.value()),
                        ],
                        stdin=stdin_file,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        text=True,
                    )
            finally:
                os.unlink(tmp_path)

            if result.returncode != 0:
                raise RuntimeError(result.stderr.strip() or "mismatch.py failed")

            generated = pd.read_csv(StringIO(result.stdout), sep="\t")
            self.generated_mismatches = generated[generated["mismatches"] > 0].copy()

            self.save_btn.setEnabled(True)
            self.offtarget_card.setEnabled(True)
            self.offtarget_card.set_note(
                "Realigns every variant against the genome and keeps only those that "
                "still hit one site inside one gene."
            )
            self.generated_chip.show()
            self.generated_chip.setValue(
                f"{len(self.generated_mismatches):,}",
                f"variants from {len(selected):,} guides",
            )
            self.update_table_with_results()

        except Exception as e:
            QMessageBox.critical(self, "Variants not generated", str(e))
        finally:
            if progress is not None:
                progress.close()

    # ------------------------------------------------------------ off-targets

    def check_offtargets(self):
        if self.generated_mismatches is None:
            QMessageBox.warning(self, "No variants", "Generate variants first.")
            return
        genome_file = self.genome_input.text()
        if not genome_file:
            QMessageBox.warning(self, "No genome", "Choose the genome to align against.")
            return

        try:
            self.progress = QProgressDialog(
                "Aligning variants against the genome…", "Cancel", 0, 0, self
            )
            self.progress.setWindowTitle("Checking off-targets")
            self.progress.setWindowModality(Qt.WindowModal)
            self.progress.canceled.connect(self.cancel_process)
            self.progress.show()

            temp_fasta = tempfile.NamedTemporaryFile(
                mode="w", suffix=".fasta", delete=False
            )
            self.temp_fasta_path = temp_fasta.name

            with temp_fasta:
                self.sequence_map = {}
                self.is_downstream = (
                    self.pam_direction_combo.currentText() == "downstream"
                )
                for _, row in self.generated_mismatches.iterrows():
                    spacer = row["spacer"]
                    # A downstream PAM is searched on the opposite strand, so the
                    # spacer and its PAM are reverse complemented together and the
                    # alignment runs as an upstream search.
                    search_seq = (
                        self.rev_comp(spacer + row["pam"])
                        if self.is_downstream
                        else spacer
                    )
                    self.sequence_map[spacer] = spacer
                    temp_fasta.write(f">{search_seq}\n{search_seq}\n")

            self.stdout_buffer = StringIO()
            self.process = QProcess(self)
            self.process.setProcessChannelMode(QProcess.SeparateChannels)
            self.process.setWorkingDirectory(REPO_ROOT)
            self.process.readyReadStandardOutput.connect(self.handle_stdout)
            self.process.readyReadStandardError.connect(self.handle_stderr)
            self.process.finished.connect(self.offtarget_process_finished)
            self.process.start(
                sys.executable,
                [
                    os.path.join(ASSETS_DIR, "targets_spy.py"),
                    self.temp_fasta_path,
                    genome_file,
                    "NGG",
                    self.mismatches_combo.currentText(),
                    "--pam-direction",
                    "upstream",
                ],
            )

        except Exception as e:
            self.cleanup()
            if hasattr(self, "progress"):
                self.progress.close()
            QMessageBox.critical(self, "Check not started", str(e))

    def handle_stdout(self):
        self.stdout_buffer.write(
            self.process.readAllStandardOutput().data().decode("utf-8")
        )

    def handle_stderr(self):
        stderr = self.process.readAllStandardError().data().decode()
        if stderr:
            self.console.print(stderr, end="")

    def cancel_process(self):
        if self.process and self.process.state() != QProcess.NotRunning:
            self.process.kill()
        self.cleanup()

    def cleanup(self):
        path = getattr(self, "temp_fasta_path", None)
        if path and os.path.exists(path):
            try:
                os.unlink(path)
            except OSError:
                pass

    def offtarget_process_finished(self, *_):
        self.progress.close()
        try:
            self.stdout_buffer.seek(0)
            off_target_data = pd.read_csv(self.stdout_buffer, sep="\t")
            self.stdout_buffer.close()

            unique_targets = off_target_data[
                (off_target_data["sites"] == 1)
                & (off_target_data["mismatches"] == 1)
                & (off_target_data["intergenic"] == 0)
            ]

            self.report_excluded(off_target_data, unique_targets)

            kept_spacers = []
            for seq in unique_targets["spacer"]:
                lookup = self.rev_comp(seq) if self.is_downstream else seq
                original = self.sequence_map.get(lookup)
                if original:
                    kept_spacers.append(original)

            before = len(self.generated_mismatches)
            self.generated_mismatches = self.generated_mismatches[
                self.generated_mismatches["spacer"].isin(kept_spacers)
            ]
            after = len(self.generated_mismatches)

            self.update_table_with_results()
            self.kept_meter.show()
            self.kept_meter.setReading(after, before)

            QMessageBox.information(
                self,
                "Off-target check finished",
                f"{after:,} variants still hit a single site inside one gene.\n"
                f"{before - after:,} were dropped. The console lists each one.",
            )

        except Exception as e:
            QMessageBox.critical(self, "Results not read", str(e))
        finally:
            self.cleanup()

    def report_excluded(self, off_target_data, unique_targets):
        """Print every dropped variant to the console, grouped by spacer."""
        excluded = off_target_data[
            ~off_target_data["spacer"].isin(unique_targets["spacer"])
        ][
            ["spacer", "target", "locus_tag", "mismatches", "sites", "genes", "intergenic"]
        ].sort_values("spacer")

        if excluded.empty:
            return

        table = Table(
            show_header=True,
            header_style="bold",
            box=DOUBLE_EDGE,
            show_edge=True,
            padding=(0, 1),
            title="Variants dropped for off-targets",
        )
        for column in excluded.columns:
            table.add_column(column)

        current_spacer = None
        for _, row in excluded.iterrows():
            if current_spacer is not None and row["spacer"] != current_spacer:
                table.add_section()
            current_spacer = row["spacer"]
            table.add_row(*[str(value) for value in row])

        Console(file=sys.stderr).print(table)

    # ----------------------------------------------------------------- table

    def update_table_with_results(self):
        if self.generated_mismatches is None:
            return

        data = self.generated_mismatches.head(1000)
        # mismatch.py appends the substitution and its score to the end of the
        # row. They are the two columns this page exists to show, so they move
        # to the front for display; the saved file keeps the original order.
        leading = ["spacer", "change_description", "y_pred", "locus_tag", "gene"]
        columns = list(self.generated_mismatches.columns)
        headers = [c for c in leading if c in columns] + [
            c for c in columns if c not in leading
        ]

        self.table.clear()
        self.table.setColumnCount(len(headers))
        self.table.setRowCount(len(data))
        self.table.setHorizontalHeaderLabels(headers)

        sequence_columns = [
            index for index, name in enumerate(headers) if name in SEQUENCE_COLUMNS
        ]
        self.table.setItemDelegate(theme.SequenceDelegate(sequence_columns, self.table))

        spacer_column = headers.index("spacer") if "spacer" in headers else None
        band = QColor("#F5F8FC")
        plain = QColor(theme.PAPER)

        current_locus = None
        shade = False
        for row_index, (_, row) in enumerate(data.iterrows()):
            locus = row.get("locus_tag")
            if locus != current_locus:
                current_locus = locus
                shade = not shade
            colour = band if shade else plain

            # change_description reads like G12A: the base that was there, the
            # one-based position, and the base now in its place.
            mismatch_position = None
            change = row.get("change_description")
            if isinstance(change, str) and len(change) > 2 and change[1:-1].isdigit():
                mismatch_position = int(change[1:-1]) - 1

            for column, name in enumerate(headers):
                value = row[name]
                text = "" if pd.isna(value) else str(value)
                item = QTableWidgetItem(text)
                item.setBackground(colour)
                if column == spacer_column and mismatch_position is not None:
                    item.setData(theme.SequenceDelegate.MISMATCH_ROLE, mismatch_position)
                if name == "change_description" and text:
                    item.setForeground(QColor(theme.ACCENT))
                if name == "y_pred" and text:
                    item.setFont(theme.mono_font(9))
                if name in ("chr", "feature_types", "sp_dir", "tar_dir"):
                    item.setForeground(QColor(theme.TEXT_FAINT))
                if name not in SEQUENCE_COLUMNS and text.lstrip("-").replace(".", "", 1).isdigit():
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(row_index, column, item)

        self.table.resizeColumnsToContents()

    # ------------------------------------------------------------------ save

    def save_mismatches(self):
        if self.generated_mismatches is None:
            QMessageBox.warning(self, "Nothing to save", "Generate variants first.")
            return

        fname, _ = QFileDialog.getSaveFileName(
            self,
            "Save variants",
            os.path.join(REPO_ROOT, "variants.tsv"),
            "Tab-separated values (*.tsv)",
        )
        if not fname:
            return
        try:
            self.generated_mismatches.to_csv(fname, sep="\t", index=False)
            QMessageBox.information(
                self,
                "Variants saved",
                f"{len(self.generated_mismatches):,} variants written to\n{fname}",
            )
        except Exception as e:
            QMessageBox.critical(self, "File not written", str(e))

    def rev_comp(self, sequence):
        return str(Seq(sequence).reverse_complement())


def main():
    from PyQt5.QtWidgets import QApplication

    app = QApplication(sys.argv)
    theme.apply_theme(app)
    gui = MismatchDesignerGUI()
    gui.resize(1280, 860)
    gui.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
