"""Barcoder Suite: the desktop front end for the CRISPR guide design toolkit.

The window is a fixed navigation rail beside a stack of tool pages. Every tool
stays one click away at all times, and each page states what it does in its own
header, so the suite can be learned without a manual.
"""

import os
import subprocess
import sys

from PyQt5.QtCore import Qt
from PyQt5.QtGui import QFont, QIcon
from PyQt5.QtWidgets import (
    QApplication,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets"))

from assets import theme
from assets.assembly_finder_gui import AssemblyFinderGUI
from assets.design_mismatches_spy_gui import MismatchDesignerGUI
from assets.find_guides_gui import FindGuidesGUI
from assets.guide_schematic import GuideSchematic

os.environ["COLUMNS"] = str(120)

REPO_ROOT = os.path.abspath(os.path.dirname(__file__))


class OverviewPage(QWidget):
    """What the suite is for, and the order the tools are meant to be used in.

    The stages really are sequential, so they are numbered; a variant library
    cannot be designed before the guides it varies exist.
    """

    STAGES = [
        ("Fetch a genome", "assembly_finder.py", "accession", "sequences/*.gb"),
        ("Design guides", "find_guides.py, targets.py", "*.gb", "guides.tsv"),
        ("Tune activity", "mismatch.py", "guides.tsv", "variants.tsv"),
    ]

    def __init__(self, parent=None):
        super().__init__(parent)

        page = QVBoxLayout(self)
        page.setContentsMargins(0, 0, 0, 0)
        page.setSpacing(0)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        body = QWidget()
        body_layout = QVBoxLayout(body)
        body_layout.setContentsMargins(18, 14, 18, 18)
        body_layout.setSpacing(11)

        hero = theme.Card(
            "Worked example",
            "A guide designed from sequences/GCA_003054575.1.gb, and variants of it "
            "scored with assets/mismatch_parameters.csv.",
        )
        hero.add(GuideSchematic())
        body_layout.addWidget(hero)

        pipeline = theme.Card("Pipeline")
        grid = QGridLayout()
        grid.setHorizontalSpacing(22)
        grid.setVerticalSpacing(5)
        for column, heading in enumerate(("Stage", "Runs", "In", "Out")):
            label = theme.field_label(heading)
            grid.addWidget(label, 0, column)
        for row, (stage, runs, takes, makes) in enumerate(self.STAGES, start=1):
            name = QLabel(stage)
            name.setFont(theme.ui_font(9, QFont.Bold))
            grid.addWidget(name, row, 0)
            for column, value in enumerate((runs, takes, makes), start=1):
                cell = QLabel(value)
                cell.setFont(theme.mono_font(9))
                cell.setStyleSheet(
                    f"color: {theme.TEXT_MUTED}; background: transparent;"
                )
                grid.addWidget(cell, row, column)
        grid.setColumnStretch(4, 1)
        pipeline.add(grid)
        body_layout.addWidget(pipeline)

        body_layout.addStretch()
        scroll.setWidget(body)
        page.addWidget(scroll, 1)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Barcoder")
        # Below this the parameter grids start clipping rather than reflowing.
        self.setMinimumSize(1040, 720)
        self.resize(1360, 900)

        icon_path = os.path.join(REPO_ROOT, "assets", "barcoder_icon.png")
        if os.path.exists(icon_path):
            self.setWindowIcon(QIcon(icon_path))

        root = QWidget()
        root_layout = QVBoxLayout(root)
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.setSpacing(0)

        self.stacked_widget = QStackedWidget()
        self.stacked_widget.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        self.overview_page = OverviewPage()
        self.find_guides_page = FindGuidesGUI()
        self.mismatch_designer_page = MismatchDesignerGUI()
        self.assembly_page = AssemblyFinderGUI()

        for page in (
            self.overview_page,
            self.find_guides_page,
            self.mismatch_designer_page,
            self.assembly_page,
        ):
            self.stacked_widget.addWidget(page)

        self.strip = theme.TabStrip("Barcoder")
        self.strip.add_tab("Overview", 0, self.show_page)
        self.strip.add_tab("Design guides", 1, self.show_page)
        self.strip.add_tab("Tune activity", 2, self.show_page)
        self.strip.add_tab("Fetch genomes", 3, self.show_page)
        self.strip.add_action("Update", self.perform_git_pull)
        self.strip.finish()

        root_layout.addWidget(self.strip)
        root_layout.addWidget(self.stacked_widget, 1)
        self.setCentralWidget(root)

        self.show_page(0)

    def show_page(self, index):
        self.stacked_widget.setCurrentIndex(index)
        self.strip.select(index)

    def perform_git_pull(self):
        try:
            result = subprocess.run(
                ["git", "pull"],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
                check=True,
            )
            QMessageBox.information(
                self, "Updated", result.stdout.strip() or "Already up to date."
            )
            restart = QMessageBox.question(
                self,
                "Restart now?",
                "The update is in place. It takes effect when Barcoder restarts.",
                QMessageBox.Yes | QMessageBox.No,
            )
            if restart == QMessageBox.Yes:
                self.relaunch_app()
        except subprocess.CalledProcessError as e:
            QMessageBox.critical(
                self, "Update failed", e.stderr.strip() or "git pull did not succeed."
            )
        except Exception as e:
            QMessageBox.critical(self, "Update failed", str(e))

    def relaunch_app(self):
        try:
            subprocess.Popen([sys.executable] + sys.argv)
            QApplication.quit()
        except Exception as e:
            QMessageBox.critical(self, "Restart failed", str(e))


def main():
    QApplication.setAttribute(Qt.AA_EnableHighDpiScaling, True)
    QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps, True)

    app = QApplication(sys.argv)
    theme.apply_theme(app)

    window = MainWindow()
    window.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
