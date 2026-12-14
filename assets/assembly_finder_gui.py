"""Fetch genomes: pull annotated assemblies from NCBI by accession.

The suite needs GenBank files with annotations on them, and getting those by
hand means several clicks per assembly on the NCBI site. This page takes a list
of accessions, downloads each one into `sequences/`, and keeps a log so the same
assembly is not fetched twice.
"""

import configparser
import os
import re
import sys

from PyQt5.QtCore import Qt, QProcess
from PyQt5.QtGui import QColor
from PyQt5.QtWidgets import (
    QAbstractItemView,
    QComboBox,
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
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

try:
    from assets import theme
except ImportError:  # running this page on its own
    import theme

ASSETS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(ASSETS_DIR)


class AssemblyFinderGUI(QWidget):
    def __init__(self):
        super().__init__()
        self.process = None
        self.stdout_buffer = ""
        self.stderr_buffer = ""
        self.log_file = os.path.join(REPO_ROOT, "download_log.tsv")
        self.initUI()
        self.read_config()
        self.load_existing_log()

    # ---------------------------------------------------------------- layout

    def initUI(self):
        self.setWindowTitle("Fetch genomes")
        page = QVBoxLayout(self)
        page.setContentsMargins(0, 0, 0, 0)
        page.setSpacing(0)
        page.addWidget(
            theme.page_header(
                "Fetch genomes",
                "Download annotated assemblies from NCBI by accession. Files land in "
                "sequences/ and are ready for Design guides as they are.",
            )
        )

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(28, 22, 28, 28)
        layout.setSpacing(16)
        layout.addWidget(self.build_request_card())
        layout.addWidget(self.build_library_card())
        layout.addStretch()
        scroll.setWidget(body)
        page.addWidget(scroll, 1)

    def build_request_card(self):
        card = theme.Card(
            "Request assemblies",
            "GCA accessions come from GenBank, GCF from RefSeq. NCBI asks for an "
            "email address so it can contact you about heavy usage; it is stored in "
            "config.ini and sent only to NCBI.",
        )

        grid = QGridLayout()
        grid.setHorizontalSpacing(14)
        grid.setVerticalSpacing(6)

        self.accessions_edit = QLineEdit()
        self.accessions_edit.setPlaceholderText("GCA_003054575.1 GCF_000005845.2")
        self.accessions_edit.setProperty("mono", "true")
        grid.addWidget(theme.field_label("Accessions, separated by spaces"), 0, 0)
        grid.addWidget(self.accessions_edit, 1, 0)

        self.source_combo = QComboBox()
        self.source_combo.addItems(["GenBank", "RefSeq"])
        grid.addWidget(theme.field_label("Source"), 0, 1)
        grid.addWidget(self.source_combo, 1, 1)

        self.email_edit = QLineEdit()
        self.email_edit.setPlaceholderText("you@institution.edu")
        grid.addWidget(theme.field_label("NCBI contact email"), 0, 2)
        grid.addWidget(self.email_edit, 1, 2)

        grid.setColumnStretch(0, 3)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(2, 2)
        card.add(grid)

        actions = QHBoxLayout()
        actions.setSpacing(12)
        self.run_button = QPushButton("Download")
        self.run_button.setProperty("variant", "primary")
        self.run_button.setCursor(Qt.PointingHandCursor)
        self.run_button.clicked.connect(self.run_script)
        actions.addWidget(self.run_button)

        cleanup_button = QPushButton("Tidy the log")
        cleanup_button.setCursor(Qt.PointingHandCursor)
        cleanup_button.clicked.connect(self.cleanup_log)
        actions.addWidget(cleanup_button)

        self.status_chip = theme.Readout("", "")
        self.status_chip.hide()
        actions.addWidget(self.status_chip)
        actions.addStretch()
        card.add(actions)
        return card

    def build_library_card(self):
        card = theme.Card(
            "Genomes on this machine",
            "Everything in sequences/, whether this tool fetched it or you put it "
            "there yourself.",
        )
        card.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        self.table = QTableWidget()
        self.table.setColumnCount(4)
        self.table.setHorizontalHeaderLabels(
            ["Accession", "Organism", "File", "Source"]
        )
        self.table.setShowGrid(False)
        self.table.setAlternatingRowColors(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(26)
        self.table.horizontalHeader().setHighlightSections(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        card.add(self.table)

        self.empty_label = QLabel(
            "Nothing in sequences/ yet.\nEnter an accession above and Barcoder will "
            "put the file there."
        )
        self.empty_label.setObjectName("CardNote")
        self.empty_label.setAlignment(Qt.AlignCenter)
        self.empty_label.setMinimumHeight(120)
        card.add(self.empty_label)

        self.library_card = card
        return card

    # ---------------------------------------------------------------- config

    def read_config(self):
        self.config_path = os.path.join(REPO_ROOT, "config.ini")
        self.config = configparser.ConfigParser()
        if os.path.exists(self.config_path):
            self.config.read(self.config_path)
        if not self.config.has_section("Entrez"):
            self.config.add_section("Entrez")
        self.email_edit.setText(self.config.get("Entrez", "email", fallback=""))

    def write_config(self, email):
        self.config.set("Entrez", "email", email)
        with open(self.config_path, "w") as f:
            self.config.write(f)

    # -------------------------------------------------------------- download

    def run_script(self):
        accessions = self.accessions_edit.text().strip()
        if not accessions:
            QMessageBox.warning(
                self, "No accessions", "Enter at least one assembly accession."
            )
            return

        email_arg = self.email_edit.text().strip()
        if not email_arg:
            QMessageBox.warning(
                self,
                "NCBI needs a contact address",
                "Enter the email address to identify these requests with.",
            )
            return

        self.write_config(email_arg)
        self.stderr_buffer = ""

        self.progress = QProgressDialog("Contacting NCBI…", "Cancel", 0, 0, self)
        self.progress.setWindowTitle("Downloading")
        self.progress.setWindowModality(Qt.WindowModal)
        self.progress.setMinimumDuration(0)
        self.progress.canceled.connect(self.cancel_process)
        self.progress.show()

        self.run_button.setEnabled(False)
        self.status_chip.setText("Downloading…")
        self.status_chip.setTone("accent")

        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.SeparateChannels)
        self.process.setWorkingDirectory(REPO_ROOT)
        self.process.readyReadStandardOutput.connect(self.handle_stdout)
        self.process.readyReadStandardError.connect(self.handle_stderr)
        self.process.finished.connect(self.process_finished)
        self.process.start(
            sys.executable,
            [
                os.path.join(ASSETS_DIR, "assembly_finder.py"),
                "--gui",
                *accessions.split(),
                "--source",
                self.source_combo.currentText(),
                "--email",
                email_arg,
            ],
        )

        if not self.process.waitForStarted(2000):
            self.progress.close()
            self.run_button.setEnabled(True)
            QMessageBox.critical(
                self, "Download not started", "assembly_finder.py could not be run."
            )

    def handle_stdout(self):
        self.stdout_buffer += self.process.readAllStandardOutput().data().decode("utf-8")

    def handle_stderr(self):
        output = self.process.readAllStandardError().data().decode("utf-8")
        for line in output.splitlines():
            if "Fetching" in line:
                self.progress.setLabelText("Looking up accessions…")
            elif "Downloading" in line:
                self.progress.setLabelText("Downloading sequences…")
            elif "Saving" in line:
                self.progress.setLabelText("Writing files to sequences/…")
            if "\t" in line and not line.startswith("["):
                self.stderr_buffer += line + "\n"

    def strip_ansi_codes(self, text):
        return re.sub(r"(?:\x1B[@-_][0-?]*[ -/]*[@-~])", "", text)

    def cancel_process(self):
        if self.process and self.process.state() != QProcess.NotRunning:
            self.process.kill()

    def process_finished(self, *_):
        self.progress.close()
        self.run_button.setEnabled(True)

        rows = [
            line.split("\t")
            for line in self.stderr_buffer.strip().splitlines()
            if "\t" in line
            and "AssemblyAccession" not in line
            and "Download complete" not in line
        ]

        self.load_existing_log()

        if rows:
            self.status_chip.setValue(f"{len(rows)}", "downloaded")
            self.status_chip.setTone("neutral")
            QMessageBox.information(
                self,
                "Download finished",
                f"{len(rows)} assembly file(s) saved to sequences/.",
            )
        else:
            self.status_chip.setValue("", "Nothing downloaded")
            self.status_chip.setTone("caution")
            QMessageBox.warning(
                self,
                "Nothing downloaded",
                "NCBI returned no assemblies for those accessions. Check the "
                "accession numbers and the source, then try again.",
            )

    # ------------------------------------------------------------------- log

    def read_log(self):
        """Return the log as (accession, organism, path, source) tuples."""
        if not os.path.exists(self.log_file):
            return []

        entries = []
        with open(self.log_file, "r") as f:
            lines = f.readlines()
        for line in lines[1:]:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 4:  # the original format carried no source column
                timestamp, accession, organism, filepath = parts
                source = (
                    "GenBank"
                    if accession.startswith("GCA")
                    else "RefSeq" if accession.startswith("GCF") else "Unknown"
                )
            elif len(parts) == 5:
                timestamp, accession, organism, filepath, source = parts
            else:
                continue
            entries.append((timestamp, accession, organism, filepath, source))
        return entries

    def scan_sequences(self):
        """List the GenBank files actually sitting in sequences/.

        The download log only knows about files this tool fetched. A genome
        copied in by hand is just as usable, so the directory is the source of
        truth and the log only supplies the organism name and the source.
        """
        directory = os.path.join(REPO_ROOT, "sequences")
        if not os.path.isdir(directory):
            return []

        logged = {
            accession: (organism, source)
            for _, accession, organism, _, source in self.read_log()
        }

        found = []
        for name in sorted(os.listdir(directory)):
            if not name.endswith((".gb", ".gbk", ".gbff")):
                continue
            path = os.path.join(directory, name)
            accession = os.path.splitext(name)[0]
            organism, source = logged.get(accession, (None, None))
            if organism is None:
                organism = self.read_organism(path)
            if source is None:
                source = (
                    "GenBank"
                    if accession.startswith("GCA")
                    else "RefSeq" if accession.startswith("GCF") else "Local"
                )
            found.append((accession, organism, name, source))
        return found

    @staticmethod
    def read_organism(path):
        """Pull the organism out of a GenBank header without parsing the file."""
        try:
            with open(path, "r", errors="replace") as f:
                for _ in range(40):
                    line = f.readline()
                    if not line:
                        break
                    if line.startswith("  ORGANISM"):
                        return line[len("  ORGANISM") :].strip()
        except OSError:
            pass
        return "Unknown organism"

    def load_existing_log(self):
        entries = self.scan_sequences()
        self.table.setRowCount(len(entries))
        self.table.setVisible(bool(entries))
        self.empty_label.setVisible(not entries)
        count = len(entries)
        self.library_card.title_label.setText(
            "Genomes on this machine"
            if not count
            else f"{count} genome on this machine"
            if count == 1
            else f"{count} genomes on this machine"
        )

        mono_columns = {0, 2}
        for row, (accession, organism, display_path, source) in enumerate(entries):
            colour = QColor("#F5F8FC") if row % 2 else QColor(theme.PAPER)
            for column, value in enumerate(
                (accession, organism, display_path, source)
            ):
                item = QTableWidgetItem(value)
                item.setBackground(colour)
                if column in mono_columns:
                    item.setFont(theme.mono_font(9))
                if column == 1:
                    item.setFont(theme.ui_font(9))
                if column == 3:
                    item.setForeground(QColor(theme.TEXT_MUTED))
                    item.setFont(theme.ui_font(9))
                self.table.setItem(row, column, item)

        self.table.resizeColumnsToContents()
        self.table.horizontalHeader().setStretchLastSection(True)
        # Hug the rows. A library of three genomes should not leave a screen of
        # empty grid under it.
        if entries:
            row_height = self.table.verticalHeader().defaultSectionSize()
            header_height = self.table.horizontalHeader().height()
            self.table.setFixedHeight(
                min(header_height + row_height * len(entries) + 4, 460)
            )

    def cleanup_log(self):
        entries = self.read_log()
        if not entries:
            QMessageBox.information(
                self, "Nothing to tidy", "There is no download log yet."
            )
            return

        kept = {}
        for timestamp, accession, organism, filepath, source in entries:
            if os.path.exists(filepath):
                kept[accession] = (timestamp, organism, filepath, source)

        with open(self.log_file, "w") as f:
            f.write("Timestamp\tAccession\tOrganism\tFilePath\tSource\n")
            for accession, (timestamp, organism, filepath, source) in kept.items():
                f.write(f"{timestamp}\t{accession}\t{organism}\t{filepath}\t{source}\n")

        removed = len(entries) - len(kept)
        self.load_existing_log()
        QMessageBox.information(
            self,
            "Log tidied",
            f"{removed} entry(ies) removed for duplicates or missing files.\n"
            f"{len(kept)} assembly(ies) remain.",
        )


def main():
    from PyQt5.QtWidgets import QApplication

    app = QApplication(sys.argv)
    theme.apply_theme(app)
    gui = AssemblyFinderGUI()
    gui.resize(1180, 760)
    gui.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
