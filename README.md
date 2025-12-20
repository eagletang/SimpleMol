# SimpleMol
SimpleMol is A WGPU 3D protein viewer written in Python.
SimpleMol uses uv to manage depencencies.
Now it's a very early stage of development, it's kind of MVP (Minimum Viable Product) or PoV (Proof of Concept).

If you enjoy the repository, please give my repo a star ⭐ ⬆️. 

## Screenshots
![screenshot](./screenshot/wireframe.png)
![screenshot](./screenshot/ballandsticks.png)
![screenshot](./screenshot/spacefill.png)
![screenshot](./screenshot/backbone.png)
![screenshot](./screenshot/ribbons.png)
![screenshot](./screenshot/backboneribbons.png)
![screenshot](./screenshot/strands.png)

## Requirements
* PySide6 6.10.0
* Pygfx 0.12.0
* scipy 1.16.3

## Current Features
-------------------

* Only support pdb file format
* Protein representation suppourt wireframe, sticks, ball and sticks, spacefill, backbone, ribbons, strands.

## Run
Tested on Python 3.11.8 and Windows 10 OS.

Clone the repository first, then use uv to run it (uv will automatically install everythin).
```bash
git clone https://github.com/eagletang/SimpleMol
cd SimpleMol
uv run SimpleMol.py
```

Acknowledgments
---------------

Thanks below wonderful open-source projects. 
Especially the [Pygfx](https://pygfx.org/) provides a solid 3D foundation for Python developers.

* [Pygfx](https://pygfx.org/)
    * Pygfx relies on wgpu-py which is built on wgpu-native to support WebGPU.

Also thanks below repos to help me learn some necessary knowledge of molecular visualization.

* [RasMol](https://github.com/rasmol/rasmol/)
* [GLmol](https://github.com/biochem-fan/GLmol/)
 


