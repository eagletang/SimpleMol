import logging
from pathlib import Path

from PySide6.QtWidgets import QApplication, QMainWindow, \
    QToolBar, QWidget, QTreeWidget, QTreeWidgetItem, \
    QSplitter, QFrame, QVBoxLayout, QFileDialog
from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QIcon, QKeySequence

from chem import PDBReader
from wgpuwindow import WGPUWindow

class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("SimpleMol")
        self.setWindowIcon(QIcon("images/app256.png"))
        self.setGeometry(100, 100, 600, 400)

        self.menu_bar = self.menuBar()
        file_menu = self.menu_bar.addMenu("&File")

        file_open = QAction(file_menu)
        file_open.setIcon(QIcon("images/open.png"))
        file_open.setText("Open")
        file_open.setShortcut(QKeySequence.Open)
        file_open.triggered.connect(self.openFile)
        file_menu.addAction(file_open)

        file_save = QAction(file_menu)
        file_save.setIcon(QIcon("images/save.png"))
        file_save.setText("Save")
        file_save.setShortcut(QKeySequence.Save)
        file_save.triggered.connect(self.saveFile)
        file_menu.addAction(file_save)

        rep_menu = self.menu_bar.addMenu("Display")
        self.rep_wireframe = QAction(rep_menu)
        self.rep_wireframe.setText("Wireframe")
        self.rep_wireframe.setCheckable(True)

        self.rep_sticks = QAction(rep_menu)
        self.rep_sticks.setText("Stiks")
        self.rep_sticks.setCheckable(True)

        self.rep_ball_stick = QAction(rep_menu)
        self.rep_ball_stick.setText("Ball and Sticks")
        self.rep_ball_stick.setCheckable(True)

        self.rep_spacefill = QAction(rep_menu)
        self.rep_spacefill.setText("Spacefill")
        self.rep_spacefill.setCheckable(True)

        self.rep_backbone = QAction(rep_menu)
        self.rep_backbone.setText("Backbone")
        self.rep_backbone.setCheckable(True)

        self.rep_ribbons = QAction(rep_menu)
        self.rep_ribbons.setText("Ribbons")
        self.rep_ribbons.setCheckable(True)

        self.rep_strands = QAction(rep_menu)
        self.rep_strands.setText("Strands")
        self.rep_strands.setCheckable(True)

        rep_menu.addAction(self.rep_wireframe)
        rep_menu.addAction(self.rep_sticks)
        rep_menu.addAction(self.rep_ball_stick)
        rep_menu.addAction(self.rep_spacefill)
        rep_menu.addSeparator()
        rep_menu.addAction(self.rep_backbone)
        rep_menu.addAction(self.rep_ribbons)
        rep_menu.addAction(self.rep_strands)

        self.rep_wireframe.triggered.connect(self.toWireframe)
        self.rep_sticks.triggered.connect(self.toSticks)
        self.rep_ball_stick.triggered.connect(self.toBallAndStick)
        self.rep_spacefill.triggered.connect(self.toSpacefill)
        self.rep_backbone.triggered.connect(self.toBackbone)
        self.rep_ribbons.triggered.connect(self.toRibbons)
        self.rep_strands.triggered.connect(self.toStrands)

        toolbar = QToolBar()
        self.addToolBar(toolbar)
        toolbar.addAction(file_open)
        toolbar.addSeparator()
        toolbar.addAction(file_save)

        self.viewer_widget = WGPUWindow(parent=self)
        self.viewer_widget.setMinimumSize(500, 600)
        self.frame = QFrame()
        self.frame.setFrameStyle(QFrame.Panel | QFrame.Plain)
        self.frame.setLineWidth(1)
        self.v_layout = QVBoxLayout()
        self.frame.setLayout(self.v_layout)
        self.v_layout.addWidget(self.viewer_widget)

        self.mol_info = QTreeWidget()
        self.mol_info.setHeaderHidden(True)

        self.splitter = QSplitter()
        self.splitter.setOrientation(Qt.Horizontal)
        self.splitter.addWidget(self.mol_info)
        self.splitter.addWidget(self.frame)
        self.setCentralWidget(self.splitter)

        self.structure = None

    def openFile(self) -> None:
        self.file_name, _ = QFileDialog.getOpenFileName(self, 
            "Open PDB File", "", \
            "PDB (*.pdb)")
        if self.file_name != "":
            file_path = Path(self.file_name)
            extension = file_path.suffix.lower()
            structure_name = file_path.stem
            if extension == ".cml":
                pass
            elif extension == ".pdb":
                try:
                    self.structure = PDBReader(self.file_name)
                    if self.mol_info.topLevelItemCount() > 0:
                        self.mol_info.clear()
                    item = QTreeWidgetItem(self.mol_info, type=0)
                    item.setText(0, structure_name)
                    # show peptide chain
                    for chain in self.structure.chains.values():
                        chain_id = chain.chainID
                        chain_item = QTreeWidgetItem(type=1)
                        chain_item.setText(0, "".join(["Chain ",str(chain_id)]))
                        item.addChild(chain_item)
                        for residue in chain.residues:
                            residue_name = residue.resName
                            residue_serial = residue.resSeq
                            if residue_name == 'HOH':
                                continue
                            residue_item = QTreeWidgetItem(type=2)
                            residue_item.setText(0, "".join(["Residue ", str(residue_serial), " ", residue_name]))
                            chain_item.addChild(residue_item)

                    self.mol_info.expandAll()
                    self.viewer_widget.setStructure(self.structure)
                    # use Wireframe model by default
                    self.rep_wireframe.setChecked(True)
                    self.rep_backbone.setChecked(False)
                    self.rep_sticks.setChecked(False)
                    self.rep_spacefill.setChecked(False)
                    self.rep_ball_stick.setChecked(False)
                    self.rep_ribbons.setChecked(False)
                    self.rep_strands.setChecked(False)
                except IOError as error:
                    logger.error(f"Failed to open file {self.file_name} \
                                 with error {error}", exc_info=True)

    def saveFile(self) -> None:
        pass

    def toWireframe(self) -> None:
        if self.rep_wireframe.isChecked():
            self.viewer_widget.displayWireframe()
        else:
            self.viewer_widget.hideWireframe()

    def toBackbone(self) -> None:
        if self.rep_backbone.isChecked():
            self.viewer_widget.displayBackbone()
        else:
            self.viewer_widget.hideBackbone()

    def toSticks(self) -> None:
        if self.rep_sticks.isChecked():
            self.viewer_widget.displaySticks()
        else:
            self.viewer_widget.hideSticks()

    def toSpacefill(self) -> None:
        if self.rep_spacefill.isChecked():
            self.viewer_widget.displaySpacefill()
        else:
            self.viewer_widget.hideSpacefill()

    def toBallAndStick(self) -> None:
        if self.rep_ball_stick.isChecked():
            self.viewer_widget.displayBallAndSticks()
        else:
            self.viewer_widget.hideBallAndSticks()

    def toRibbons(self) -> None:
        if self.rep_ribbons.isChecked():
            self.viewer_widget.displayRibbons()
        else:
            self.viewer_widget.hideRibbons()

    def toStrands(self) -> None:
        if self.rep_strands.isChecked():
            self.viewer_widget.displayStrands()
        else:
            self.viewer_widget.hideStrands()

logger = logging.getLogger(__name__)
app = QApplication()
window = MainWindow()
window.show()
app.exec()
