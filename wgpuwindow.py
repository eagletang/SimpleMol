from PySide6.QtWidgets import QWidget, QApplication, QHBoxLayout
import pygfx as gfx
import pylinalg as la
from rendercanvas.qt import QRenderWidget
import numpy as np
from scipy.interpolate import splev, splprep

from chem import Structure, getCenter, getBonds, \
    findElementColorBySymbol, findElementvdwRadiusBySymbol

class WGPUWindow(QWidget):
    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.resize(self.width(), self.height())

        # create canvas, renderer, scene
        self.canvas = QRenderWidget(parent=self)
        self.renderer = gfx.WgpuRenderer(self.canvas)
        self.scene = gfx.Scene()

        # setup camera
        self.camera = gfx.PerspectiveCamera(60, 16 / 9, depth_range=(0.1, 2000))
        self.camera.local.position = (15, 15, 30)
        self.camera.show_pos((0, 0, 0))
        self.controller = gfx.TrackballController(self.camera, register_events=self.renderer)
        self.scene.add(gfx.AmbientLight(), self.camera.add(gfx.DirectionalLight()))

        # update canvas
        self.canvas.request_draw(self.animate)

        # setup layout
        layout = QHBoxLayout()
        layout.setContentsMargins(0, 0, 0, 0)
        self.setLayout(layout)
        layout.addWidget(self.canvas)

    def animate(self) -> None:
        self.renderer.render(self.scene, self.camera)

    # setup the sturcture need to be displayed    
    def setStructure(self, structure: Structure) -> None:
        self.structure = structure
        self.atoms = self.structure.atoms
        self.num_atoms = len(self.atoms)
        self.ca_atoms = [atom for atom in self.atoms if atom.name == 'CA']
        self.o_atoms = [atom for atom in self.atoms if atom.name == 'O' and (not atom.isHetero)]
        coordinates = np.array([atom.coord for atom in self.atoms])
        self.mol_center = getCenter(coordinates)
        self.bonds = getBonds(self.atoms)
        # process ca atoms in helixes and sheets
        for atom in self.ca_atoms:
            resSeq = atom.resSeq
            for helix in self.structure.helixes:
                if resSeq >= helix.initSeqNum and resSeq <= helix.endSeqNum:
                    atom.isSecondary = True
            for sheet in self.structure.sheets:
                if resSeq >= sheet.initSeqNum and resSeq <= sheet.endSeqNum:
                    atom.isSecondary = True

        self.displayMolecule()
        self.camera.show_pos(self.mol_center)

    # display protein
    def displayMolecule(self) -> None:
        # reset scene
        self.scene.clear()
        self.scene.add(gfx.AmbientLight(), self.camera.add(gfx.DirectionalLight()))
        # init all modesl
        self.wireframe_model = None
        self.backbone_model = None
        self.sticks_model = None
        self.spacefill_model = None
        self.ball_stick_model = None
        self.ribbons_model = None
        self.strands_model = None
        self.displayWireframe()

    # display Wireframe model
    def displayWireframe(self) -> None:
        if self.wireframe_model is None:
            self.wireframe_model = gfx.Group()
            for bond in self.bonds:
                # length of line is half of chemical bond
                line1_position = [bond.atom1.coord, bond.midpoint]
                material1 = gfx.LineMaterial(color=bond.color1)
                line1 = gfx.Line(
                    gfx.Geometry(positions=line1_position),
                    material1,
                )
                self.wireframe_model.add(line1)
                line2_position = [bond.atom2.coord, bond.midpoint]
                material2 = gfx.LineMaterial(color=bond.color2)
                line2 = gfx.Line(
                    gfx.Geometry(positions=line2_position),
                    material2,
                )
                self.wireframe_model.add(line2)
        self.scene.add(self.wireframe_model)
        self.canvas.update()

    def hideWireframe(self) -> None:
        if self.wireframe_model is not None:
            self.scene.remove(self.wireframe_model)
            self.canvas.update()

    # display Sticks model
    def displaySticks(self) -> None:
        if self.sticks_model is None:
            self.sticks_model = gfx.Group()
            radius = 0.15
            sphere = gfx.sphere_geometry(radius, 32, 32)
            for i in range(self.num_atoms):
                if self.atoms[i].isHetero:
                    continue
                color = findElementColorBySymbol(self.atoms[i].element)
                material = gfx.MeshPhongMaterial(color=color)
                ball = gfx.Mesh(sphere, material)
                ball.local.position = self.atoms[i].coord
                self.sticks_model.add(ball)
            for bond in self.bonds:
                cylinder = gfx.cylinder_geometry(radius, radius, height=bond.distance * 0.5, radial_segments=32)
                material1 = gfx.MeshPhongMaterial(color=bond.color1)
                stick1 = gfx.Mesh(cylinder, material1)
                stick1.world.position = (bond.atom1.coord + bond.midpoint) * 0.5
                stick1.world.rotation = la.quat_from_vecs((0, 0, 1), bond.direction)
                self.sticks_model.add(stick1)
                material2 = gfx.MeshPhongMaterial(color=bond.color2)
                stick2 = gfx.Mesh(cylinder, material2)
                stick2.world.position = (bond.atom2.coord + bond.midpoint) * 0.5
                stick2.world.rotation = la.quat_from_vecs((0, 0, 1), bond.direction)
                self.sticks_model.add(stick2)
        self.scene.add(self.sticks_model)
        self.canvas.update()

    def hideSticks(self) -> None:
        if self.sticks_model is not None:
            self.scene.remove(self.sticks_model)
            self.canvas.update()

    # display ball and sticks model
    def displayBallAndSticks(self) -> None:
        if self.ball_stick_model is None:
            self.ball_stick_model = gfx.Group()
            radius = 0.4
            sphere = gfx.sphere_geometry(radius, 32, 32)
            for i in range(self.num_atoms):
                if self.atoms[i].isHetero:
                    continue
                color = findElementColorBySymbol(self.atoms[i].element)
                material = gfx.MeshPhongMaterial(color=color)
                ball = gfx.Mesh(sphere, material)
                ball.local.position = self.atoms[i].coord
                self.ball_stick_model.add(ball)
            radius = 0.2
            for bond in self.bonds:
                cylinder = gfx.cylinder_geometry(radius, radius, height=bond.distance * 0.5, radial_segments=32)
                material1 = gfx.MeshPhongMaterial(color=bond.color1)
                stick1 = gfx.Mesh(cylinder, material1)
                stick1.world.position = (bond.atom1.coord + bond.midpoint) * 0.5
                stick1.world.rotation = la.quat_from_vecs((0, 0, 1), bond.direction)
                self.ball_stick_model.add(stick1)
                material2 = gfx.MeshPhongMaterial(color=bond.color2)
                stick2 = gfx.Mesh(cylinder, material2)
                stick2.world.position = (bond.atom2.coord + bond.midpoint) * 0.5
                stick2.world.rotation = la.quat_from_vecs((0, 0, 1), bond.direction)
                self.ball_stick_model.add(stick2)
        self.scene.add(self.ball_stick_model)
        self.canvas.update()

    def hideBallAndSticks(self) -> None:
        if self.ball_stick_model is not None:
            self.scene.remove(self.ball_stick_model)
            self.canvas.update()

    # display Spacefill model
    def displaySpacefill(self) -> None:
        if self.spacefill_model is None:
            self.spacefill_model = gfx.Group()
            sphere = gfx.sphere_geometry()
            for i in range(self.num_atoms):
                if self.atoms[i].isHetero:
                    continue
                color = findElementColorBySymbol(self.atoms[i].element)
                material = gfx.MeshPhongMaterial(color=color)
                ball = gfx.Mesh(sphere, material)
                vdw = findElementvdwRadiusBySymbol(self.atoms[i].element)
                ball.local.scale_x = vdw
                ball.local.scale_y = vdw
                ball.local.scale_z = vdw
                ball.local.position = self.atoms[i].coord
                self.spacefill_model.add(ball)
        self.scene.add(self.spacefill_model)
        self.canvas.update()

    def hideSpacefill(self) -> None:
        if self.spacefill_model is not None:
            self.scene.remove(self.spacefill_model)
            self.canvas.update()

    # display backbone model
    def displayBackbone(self) -> None:
        if self.backbone_model is None:
            self.backbone_model = gfx.Group()
            # spheres represent atoms
            radius = 0.3
            sphere = gfx.sphere_geometry(radius, 32, 32)
            for i in range(len(self.ca_atoms)):
                color = findElementColorBySymbol(self.ca_atoms[i].element)
                material = gfx.MeshPhongMaterial(color=color)
                ball = gfx.Mesh(sphere, material)
                ball.local.position = self.ca_atoms[i].coord
                self.backbone_model.add(ball)
            # cylinders represent bonds
            for i in range(len(self.ca_atoms) - 1):
                if self.ca_atoms[i + 1].chainID == self.ca_atoms[i].chainID:
                    # calculate the direction, distance and mid point between ca carbons
                    direction = self.ca_atoms[i + 1].coord - self.ca_atoms[i].coord
                    height = np.linalg.norm(direction)
                    cylinder = gfx.cylinder_geometry(radius, radius, height=height * 0.5)
                    midpoint = (self.ca_atoms[i + 1].coord + self.ca_atoms[i].coord) * 0.5
                    color = findElementColorBySymbol(self.ca_atoms[i + 1].element)
                    material1 = gfx.MeshPhongMaterial(color=color)
                    stick1 = gfx.Mesh(cylinder, material1)
                    stick1.world.position = (self.ca_atoms[i + 1].coord + midpoint) * 0.5
                    stick1.world.rotation = la.quat_from_vecs((0, 0, 1), direction)
                    self.backbone_model.add(stick1)
                    color = findElementColorBySymbol(self.ca_atoms[i].element)
                    material2 = gfx.MeshPhongMaterial(color=color)
                    stick2 = gfx.Mesh(cylinder, material2)
                    stick2.world.position = (self.ca_atoms[i].coord + midpoint) * 0.5
                    stick2.world.rotation = la.quat_from_vecs((0, 0, 1), direction)
                    self.backbone_model.add(stick2)
        self.scene.add(self.backbone_model)
        self.canvas.update()

    def hideBackbone(self) -> None:
        if self.backbone_model is not None:
            self.scene.remove(self.backbone_model)
            self.canvas.update()

    # display ribbons model
    def displayRibbons(self) -> None:
        if self.ribbons_model is None:
            self.ribbons_model = gfx.Group()
            # setup color of ribbons
            num_ca_atoms = len(self.ca_atoms)
            total_colors = []
            color_count = 0
            for i in range(num_ca_atoms):
                total_colors.append(gfx.Color.from_hsv(240.0 / 360 * (1 - i / num_ca_atoms), 1, 0.9))
            
            coilWidth = 0.3
            helixSheetWidth = 1.3
            # generate ribbons in every chain
            for key in self.structure.chains:
                # calculate vectors between CA-O
                chain_ca_atoms = [atom for atom in self.ca_atoms if atom.chainID == key]
                chain_o_atoms = [atom for atom in self.o_atoms if atom.chainID == key]
                ca_o_vectors = []
                prev_ca_o_vector = None
                num_chain_ca_atoms = len(chain_ca_atoms)
                for i in range(num_chain_ca_atoms):
                    vector = chain_o_atoms[i].coord - chain_ca_atoms[i].coord
                    distance = np.linalg.norm(vector)
                    normalized_vector = vector / distance
                    if chain_ca_atoms[i].isSecondary:
                        normalized_vector *= helixSheetWidth
                    else:
                        normalized_vector *= coilWidth
                    if (prev_ca_o_vector is not None and (np.dot(normalized_vector, prev_ca_o_vector) < 0)):
                        normalized_vector = -normalized_vector
                    prev_ca_o_vector = normalized_vector
                    ca_o_vectors.append(prev_ca_o_vector)

                # setup two edges of ribbon
                div = 6
                ii = np.linspace(0, 1, num_chain_ca_atoms * div)
                points1 = []
                points2 = []
                for i in range(num_chain_ca_atoms):
                    point = chain_ca_atoms[i].coord - ca_o_vectors[i]
                    points1.append(point)
                    point = chain_ca_atoms[i].coord + ca_o_vectors[i]
                    points2.append(point)
                guide_points1 = np.array(points1)
                x,y,z=zip(*guide_points1)
                tck, u = splprep([x, y, z], s=0)
                xs1, ys1, zs1 = splev(ii, tck)
                guide_points2 = np.array(points2)
                x,y,z=zip(*guide_points2)
                tck, u = splprep([x, y, z], s=0)
                xs2, ys2, zs2 = splev(ii, tck)
                pos = []
                for i in range(len(xs1)):
                    pos.append([xs1[i], ys1[i], zs1[i]])
                    pos.append([xs2[i], ys2[i], zs2[i]])
                vertices = np.array(pos).astype(np.float32)

                faces = []
                for i in range(len(xs1) - 1):
                    faces.append((i * 2, i * 2 + 2, i * 2 + 1))
                    faces.append((i * 2 + 1, i * 2 + 2, i * 2 + 3))
                indices = np.array(faces).astype(np.int32)

                colors = []
                for i in range(num_chain_ca_atoms * div):
                    index = int(min(num_ca_atoms - 1, (color_count + div / 2) // div))
                    colors.append(total_colors[index])
                    colors.append(total_colors[index])
                    color_count += 1

                ribbon_mesh = gfx.Mesh(
                    gfx.Geometry(
                        indices=indices,
                        positions=vertices,
                        colors=colors
                    ),
                    gfx.MeshPhongMaterial(shininess=10)
                )
                self.ribbons_model.add(ribbon_mesh)
        self.scene.add(self.ribbons_model)
        self.canvas.update()

    def hideRibbons(self) -> None:
        if self.ribbons_model is not None:
            self.scene.remove(self.ribbons_model)
            self.canvas.update()

    # display strands model
    def displayStrands(self) -> None:
        if self.strands_model is None:
            self.strands_model = gfx.Group()
            # setup color of strands
            num_ca_atoms = len(self.ca_atoms)
            total_colors = []
            color_count = 0
            for i in range(num_ca_atoms):
                total_colors.append(gfx.Color.from_hsv(240.0 / 360 * (1 - i / num_ca_atoms), 1, 0.9))
            
            coilWidth = 0.3
            helixSheetWidth = 1.3
            # generate strands in every chain
            for key in self.structure.chains:
                # calculate vectors between CA-O
                chain_ca_atoms = [atom for atom in self.ca_atoms if atom.chainID == key]
                chain_o_atoms = [atom for atom in self.o_atoms if atom.chainID == key]
                ca_o_vectors = []
                prev_ca_o_vector = None
                num_chain_ca_atoms = len(chain_ca_atoms)
                for i in range(num_chain_ca_atoms):
                    vector = chain_o_atoms[i].coord - chain_ca_atoms[i].coord
                    distance = np.linalg.norm(vector)
                    normalized_vector = vector / distance
                    if chain_ca_atoms[i].isSecondary:
                        normalized_vector *= helixSheetWidth
                    else:
                        normalized_vector *= coilWidth
                    if (prev_ca_o_vector is not None and (np.dot(normalized_vector, prev_ca_o_vector) < 0)):
                        normalized_vector = -normalized_vector
                    prev_ca_o_vector = normalized_vector
                    ca_o_vectors.append(prev_ca_o_vector)

                div = 6
                ii = np.linspace(0, 1, num_chain_ca_atoms * div)
                colors = []
                for i in range(num_chain_ca_atoms * div):
                    index = int(min(num_ca_atoms - 1, (color_count + div / 2) // div))
                    colors.append(total_colors[index])
                    color_count += 1
                num_strands = 6
                for j in range(num_strands):
                    delta = -1.0 + 2.0 / (num_strands - 1) * j
                    points = []
                    for i in range(num_chain_ca_atoms):
                        point = chain_ca_atoms[i].coord + ca_o_vectors[i] * delta
                        points.append(point)
                    guide_points = np.array(points)
                    x,y,z=zip(*guide_points)
                    tck, u = splprep([x, y, z], s=0)
                    xs, ys, zs = splev(ii, tck)
                    positions = np.column_stack([xs, ys, zs]).astype(np.float32)
                    line = gfx.Line(
                        gfx.Geometry(positions=positions, colors=colors),
                        gfx.LineMaterial(thickness=1.0, color_mode="face"),
                    )
                    self.strands_model.add(line)
        self.scene.add(self.strands_model)
        self.canvas.update()

    def hideStrands(self) -> None:
        if self.strands_model is not None:
            self.scene.remove(self.strands_model)
            self.canvas.update()


def test() -> None:
    app = QApplication([])
    window = WGPUWindow()
    window.show()
    app.exec()

if __name__ == "__main__":
    test()

