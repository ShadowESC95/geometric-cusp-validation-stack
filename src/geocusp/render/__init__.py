"""Figures of the geometry: scenes built from the repository's objects, drawn by matplotlib, VTK, ParaView or Blender,
or exported as exact solids through SALOME or FreeCAD. See docs/STUDIO.md."""
from .api import BACKENDS, RenderOptions, available_backends, default_output_dir, render, scene_params
from .scene import Marker, Mesh, Polyline, Primitive, Scene
from .scenes import SCENES, build

__all__ = ["BACKENDS", "RenderOptions", "available_backends", "default_output_dir", "render", "scene_params",
           "Marker", "Mesh", "Polyline", "Primitive", "Scene", "SCENES", "build"]
