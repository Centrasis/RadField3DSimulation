import subprocess
import os
import re
import random
from typing import List, Union, Any
from rich.progress import Progress, SpinnerColumn, TimeElapsedColumn
from rich import print
import argparse
import torch
import json
import shutil
from typing import NamedTuple
import datetime
import platform
from helpers import join_rf3_file, add_patient_translation, mark_patient_overlap
from helpers.metadata_field import PATIENT_OVERLAP_KEY
from helpers.join_field import VMF_JOIN_MODES

# RadField3D's exit code for a pose in which the C-arm (meshes of Type CArm) collides with other geometry
# (CArm::POSE_COLLISION_EXIT_CODE): nothing was simulated, the sample is dropped.
POSE_COLLISION_EXIT_CODE = 3
import uuid
import math
from copy import deepcopy
import logging
from rich.logging import RichHandler


pattern_energy = re.compile(r"Set X-Ray source energy to: ([\de\+\-]+)eV")
pattern_rotation = re.compile(r"Set X-Ray source roation \((\d+).\, (\d+).\)")
pattern_loc = re.compile(r"Set X-Ray source location to \(([\+\-\d\.]+)\, ([\+\-\d\.]+)\, ([\+\-\d\.]+)\)")
pattern_voxel_and_particles = re.compile(r"Start simulating with voxel dimension: ([\d\.\+]+)m and an particle count of ([\d\.]+)")


logging.basicConfig(
    level="NOTSET",
    format="%(message)s",
    datefmt="[%X]",
    handlers=[RichHandler(
        rich_tracebacks=True,
        tracebacks_show_locals=True,
        markup=True,
        show_path=True
    )]
)
LOGGER = logging.getLogger("RadField3D-Generator")


def _abs_cos_integral(phi: float) -> float:
    """Antiderivative of |cos| (radians), continuous and increasing: 2n + (-1)^n sin(phi) with n = round(phi / pi)."""
    n = math.floor((phi + math.pi / 2.0) / math.pi)
    return 2.0 * n + (-1.0) ** n * math.sin(phi)


def sample_phi_uniform_on_sphere(lo_deg: float, hi_deg: float) -> float:
    """Draw source_angle_phi (degrees) in [lo, hi] so that the beam directions are uniform on the sphere.

    The beam is d = Rx(theta) Ry(phi) (0, 0, -1) = (-sin phi, cos phi sin theta, -cos phi cos theta), whose area element
    is |cos phi| dphi dtheta: phi takes the density |cos phi| (inverse transform of its antiderivative), theta stays
    uniform. Uniform phi instead crowds the beams at the poles of this parametrisation, +-X (lateral beams, ~2x).
    """
    lo, hi = math.radians(lo_deg), math.radians(hi_deg)
    g = random.uniform(_abs_cos_integral(lo), _abs_cos_integral(hi))
    n = math.floor((g + 1.0) / 2.0)
    phi = n * math.pi + math.asin(max(-1.0, min(1.0, g - 2.0 * n)))
    return min(max(math.degrees(phi), min(lo_deg, hi_deg)), max(lo_deg, hi_deg))


class ParameterValue(NamedTuple):
    name: str
    value: Any

    @staticmethod
    def from_json(json: dict) -> "ParameterValue":
        name = json["name"]
        assert isinstance(name, str), "Name must be a string"
        name = name.lower()
        assert name in Parameter.VALID_NAMES, f"Parameter name must be one of {Parameter.VALID_NAMES} not {name}"
        return ParameterValue(
            name=name,
            value=json["value"]
        )


class Parameter(object):
    VALID_NAMES = ["energy", "source_distance", "source_angle_phi", "source_angle_theta", "source_angle_psi", "source_opening_angle", "source_shape", "source_spectra", "geometry", "tracer_algorithm", "bin_count", "voxel_size", "particles", "world_dim", "world_material", "angular_resolution"]

    def __init__(self, name: str, range: Union[tuple[int, int], tuple[float, float], list[any]], is_range: bool = None):
        self.name = name.lower()
        assert name in Parameter.VALID_NAMES, f"Parameter name must be one of {Parameter.VALID_NAMES} not {name}"
        self.range = list(range) if isinstance(range, (list, set, tuple)) else [range]
        assert len(range) > 0, "Range must have at least one element"
        # A vector range specifies a rectangle-beam collimation as a MIN vector and a MAX vector, i.e.
        # [[x_min, y_min], [x_max, y_max]]. Each axis is sampled independently between the two corner
        # vectors and joined into an "x y" string. A single fixed size is a value ("0.1 0.1" or [0.1, 0.1]).
        def _is_numeric_vec(e):
            return isinstance(e, (list, tuple)) and len(e) >= 1 and all(isinstance(v, (int, float)) for v in e)
        self.is_vector_range = (
            len(self.range) == 2 and _is_numeric_vec(self.range[0]) and _is_numeric_vec(self.range[1])
            and len(self.range[0]) == len(self.range[1])
        )
        if self.is_vector_range:
            self.is_range = False
        elif is_range is None:
            self.is_range = len(range) == 2 and ((isinstance(range[0], int) and isinstance(range[1], int)) or (isinstance(range[0], float) and isinstance(range[1], float)))
        else:
            self.is_range = is_range

    def sample(self) -> Any:
        if self.is_vector_range:
            lo, hi = self.range[0], self.range[1]
            components = [
                random.randint(a, b) if isinstance(a, int) and isinstance(b, int) else random.uniform(a, b)
                for a, b in zip(lo, hi)
            ]
            return " ".join(str(c) for c in components)
        if self.is_range:
            if self.name == "source_angle_phi":
                return sample_phi_uniform_on_sphere(float(self.range[0]), float(self.range[1]))
            if isinstance(self.range[0], int):
                return random.randint(self.range[0], self.range[1])
            elif isinstance(self.range[0], float):
                return random.uniform(self.range[0], self.range[1])
            else:
                raise Exception("Range must be either int or float")
        else:
            idx = random.randint(0, len(self.range) - 1)
            return self.range[idx]

    def get_value(self) -> Any:
        """Get the value of the parameter if it is not a range, otherwise raise an exception."""
        if self.is_range or self.is_vector_range:
            raise Exception("Cannot get value of a range parameter, use sample() instead")
        else:
            return self.range[0]

    value = property(get_value)

    @staticmethod
    def from_json(json: dict) -> "Parameter":
        range = json["range"] if "range" in json else None
        is_range = range is not None
        if range is None and "value" in json:
            range = [json["value"]]
        if range is None and "values" in json:
            range = json["values"]
        assert range is not None, "Range must be defined in the json object"

        return Parameter(
            name=json["name"],
            range=range,
            is_range=is_range
        )


class FixedParameterValueSet(object):
    def __init__(self, values: List[ParameterValue]):
        self.values = values


class ParameterSelector:
    def get_n_samples(self) -> int:
        pass

    def __next__(self) -> list[ParameterValue]:
        pass

    def __iter__(self):
        return self
    
    def __len__(self):
        return self.get_n_samples()
    
    def __getitem__(self, item) -> list[ParameterValue]:
        pass

    def get_max_energy(self) -> float:
        pass


class ParameterSequence(ParameterSelector):
    def __init__(self, parameters_file: str):
        file_content = json.load(open(parameters_file, "r"))
        assert "Metaparameters" in file_content, "Metaparameters must be defined in the sequence file"
        assert "ParameterSets" in file_content, "ParameterSets must be defined in the sequence file"
        self.parameter_sets: List[FixedParameterValueSet] = [
            FixedParameterValueSet(
                [
                    ParameterValue.from_json(val)
                    for val in pset
                ]
            )
            for pset in file_content["ParameterSets"]
        ]
        geometry_file = Parameter("geometry", [file_content["Metaparameters"]["GeometryFile"]]) if "GeometryFile" in file_content["Metaparameters"] else None
        particles = Parameter("particles", [file_content["Metaparameters"]["Particles"]]) if "Particles" in file_content["Metaparameters"] else None
        tracer_algo = Parameter("tracer_algorithm", [file_content["Metaparameters"]["TracerAlgorithm"]]) if "TracerAlgorithm" in file_content["Metaparameters"] else None
        bin_count = Parameter("bin_count", [file_content["Metaparameters"]["BinCount"]]) if "BinCount" in file_content["Metaparameters"] else None
        voxel_size = Parameter("voxel_size", [file_content["Metaparameters"]["VoxelSize"]]) if "VoxelSize" in file_content["Metaparameters"] else None
        world_dim = Parameter("world_dim", [file_content["Metaparameters"]["WorldDim"]]) if "WorldDim" in file_content["Metaparameters"] else None
        angular_resolution = Parameter("angular_resolution", [file_content["Metaparameters"]["AngularResolution"]]) if "AngularResolution" in file_content["Metaparameters"] else None
        world_material = Parameter("world_material", [file_content["Metaparameters"]["WorldMaterial"]]) if "WorldMaterial" in file_content["Metaparameters"] else None

        for i, pset in enumerate(self.parameter_sets):
            all_names = [p.name for p in pset.values]
            if not any([p.name == "geometry" for p in pset.values]) and geometry_file is not None:
                pset.values.append(geometry_file)
            if not any([p.name == "particles" for p in pset.values]) and particles is not None:
                pset.values.append(particles)
            if not any([p.name == "tracer_algorithm" for p in pset.values]) and tracer_algo is not None:
                pset.values.append(tracer_algo)
            if not any([p.name == "bin_count" for p in pset.values]) and bin_count is not None:
                pset.values.append(bin_count)
            if not any([p.name == "voxel_size" for p in pset.values]) and voxel_size is not None:
                pset.values.append(voxel_size)
            if not any([p.name == "world_dim" for p in pset.values]) and world_dim is not None:
                pset.values.append(world_dim)
            if not any([p.name == "angular_resolution" for p in parameters]) and angular_resolution is not None:
                pset.values.append(angular_resolution)
            if not any([p.name == "world_material" for p in pset.values]) and world_material is not None:
                pset.values.append(world_material)
            assert len(set(all_names)) == len(all_names), f"Parameter names must be unique, found duplicates in set {i}"

        self.idx = 0
        self.max_energy = file_content["Metaparameters"]["MaxEnergy"]

    def get_n_samples(self) -> int:
        return len(self.parameter_sets)
    
    def get_max_energy(self) -> float:
        return self.max_energy
    
    def __iter__(self):
        self.idx = 0
        return self
    
    def __next__(self) -> list[ParameterValue]:
        if self.idx >= len(self.parameter_sets):
            raise StopIteration
        self.idx += 1
        pset = self.parameter_sets[self.idx - 1]
        return pset.values
    
    def __getitem__(self, item) -> list[ParameterValue]:
        self.idx = item
        return next(self)


class ParameterizedSampler(ParameterSelector):
    def __init__(self, parameters: List[Parameter], n_samples: int, max_energy: float):
        self.parameters = parameters
        self.n_samples = n_samples
        self.max_energy = max_energy
        self.idx = 0

    @staticmethod
    def load_from(definition_file: str):
        file_content = json.load(open(definition_file, "r"))
        assert "Metaparameters" in file_content, "Metaparameters must be defined in the dataset definition file"
        max_energy = file_content["Metaparameters"]["MaxEnergy"]
        assert "Parameters" in file_content, "Parameters must be defined in the dataset definition file"
        parameters: List[Parameter] = [
            Parameter.from_json(p)
            for p in file_content["Parameters"]
        ]
        
        geometry_file = Parameter("geometry", [file_content["Metaparameters"]["GeometryFile"]]) if "GeometryFile" in file_content["Metaparameters"] else None
        particles = Parameter("particles", [file_content["Metaparameters"]["Particles"]]) if "Particles" in file_content["Metaparameters"] else None
        tracer_algo = Parameter("tracer_algorithm", [file_content["Metaparameters"]["TracerAlgorithm"]]) if "TracerAlgorithm" in file_content["Metaparameters"] else None
        bin_count = Parameter("bin_count", [file_content["Metaparameters"]["BinCount"]]) if "BinCount" in file_content["Metaparameters"] else None
        voxel_size = Parameter("voxel_size", [file_content["Metaparameters"]["VoxelSize"]]) if "VoxelSize" in file_content["Metaparameters"] else None
        world_dim = Parameter("world_dim", [file_content["Metaparameters"]["WorldDim"]]) if "WorldDim" in file_content["Metaparameters"] else None
        angular_resolution = Parameter("angular_resolution", [file_content["Metaparameters"]["AngularResolution"]]) if "AngularResolution" in file_content["Metaparameters"] else None
        world_material = Parameter("world_material", [file_content["Metaparameters"]["WorldMaterial"]]) if "WorldMaterial" in file_content["Metaparameters"] else None
        
        if not any([p.name == "geometry" for p in parameters]) and geometry_file is not None:
            parameters.append(geometry_file)
        if not any([p.name == "particles" for p in parameters]) and particles is not None:
            parameters.append(particles)
        if not any([p.name == "tracer_algorithm" for p in parameters]) and tracer_algo is not None:
            parameters.append(tracer_algo)
        if not any([p.name == "bin_count" for p in parameters]) and bin_count is not None:
            parameters.append(bin_count)
        if not any([p.name == "voxel_size" for p in parameters]) and voxel_size is not None:
            parameters.append(voxel_size)
        if not any([p.name == "world_dim" for p in parameters]) and world_dim is not None:
            parameters.append(world_dim)
        if not any([p.name == "angular_resolution" for p in parameters]) and angular_resolution is not None:
            parameters.append(angular_resolution)
        if not any([p.name == "world_material" for p in parameters]) and world_material is not None:
            parameters.append(world_material)

        all_names = [p.name for p in parameters]
        assert len(set(all_names)) == len(all_names), "Parameter names must be unique"
        n_samples = file_content["Metaparameters"]["nSamples"]
        assert isinstance(n_samples, int), "nSamples must be an integer"
        return ParameterizedSampler(
            parameters=parameters,
            n_samples=n_samples,
            max_energy=max_energy
        )

    def get_n_samples(self) -> int:
        return self.n_samples
    
    def get_max_energy(self) -> float:
        return self.max_energy
    
    def __iter__(self):
        self.idx = 0
        return self
    
    def __next__(self) -> list[ParameterValue]:
        if self.idx >= self.n_samples:
            raise StopIteration
        self.idx += 1
        return [
            ParameterValue(
                name=p.name,
                value=p.sample()
            )
            for p in self.parameters
        ]
    
    def __getitem__(self, item) -> list[ParameterValue]:
        self.idx = item
        return next(self)


class GeometrySampler(object):
    """Samples the geometry transformations of a dataset definition ("GeometryTransformations") per field.

    Two kinds of entries:

    * **Mesh entry** — the key is a mesh name, the value maps "Translation" / "Rotation" / "Scale" to per-axis ranges.
      The sampled values *replace* the mesh's own values (kept as it was, so existing definitions reproduce).
    * **Group entry** — the key is a free name and the value lists the moved meshes under "Meshes", e.g.
      ``"patient_on_table": {"Meshes": ["patient", "HardDesk"], "Translation": {"X": [-0.25, 0.25]}}``.
      One translation is drawn per field and *added* to every listed mesh's own translation, so the meshes move
      rigidly together and keep their arrangement. Children move with their parent and are not listed. Groups only
      take a "Translation" (a per-mesh rotation would not rotate the group as a whole).

    Every named mesh must exist in the description and may appear in only one entry.
    """
    GROUP_MESHES_KEY = "Meshes"

    def __init__(self, geometry_desc_file: str, object_tranformation_ranges: dict):
        """
        Initializes the GeometrySampler with a geometry file and transformation ranges.
        
        :param geometry_desc_file: Path to the original geometry description file.
        :param object_tranformation_ranges: Dictionary with transformation ranges for the geometry objects.
        """
        self.geometry_desc_file = geometry_desc_file
        self.object_transformation_ranges = object_tranformation_ranges
        self.mesh_entries = {name: ranges for name, ranges in object_tranformation_ranges.items() if self.GROUP_MESHES_KEY not in ranges}
        self.group_entries = {}
        for name, entry in object_tranformation_ranges.items():
            if self.GROUP_MESHES_KEY not in entry:
                continue
            meshes = entry[self.GROUP_MESHES_KEY]
            if not isinstance(meshes, list) or len(meshes) == 0 or not all(isinstance(m, str) for m in meshes):
                raise ValueError(f"Geometry group '{name}': '{self.GROUP_MESHES_KEY}' must be a non-empty list of mesh names, got {meshes}")
            transforms = {k: v for k, v in entry.items() if k != self.GROUP_MESHES_KEY}
            if set(transforms) != {"Translation"}:
                raise ValueError(f"Geometry group '{name}' may only define a 'Translation' (applied as an offset to every listed mesh), got {sorted(transforms)}")
            self.group_entries[name] = {"meshes": list(meshes), "Translation": transforms["Translation"]}
        owners = {}
        for name in self.mesh_entries:
            owners.setdefault(name, []).append(name)
        for name, group in self.group_entries.items():
            for mesh in group["meshes"]:
                owners.setdefault(mesh, []).append(name)
        duplicates = {mesh: entries for mesh, entries in owners.items() if len(entries) > 1}
        if duplicates:
            raise ValueError(f"Meshes appear in more than one GeometryTransformations entry: {duplicates}")

    @staticmethod
    def can_load_from(definition_file: str) -> bool:
        """
        Checks if the geometry sampler can be loaded from the given definition file.
        
        :param definition_file: Path to the geometry definition file.
        :return: True if the geometry sampler can be loaded, False otherwise.
        """
        if not os.path.exists(definition_file):
            return False
        file_content = json.load(open(definition_file, "r"))
        has_fields = "GeometryTransformations" in file_content and "Metaparameters" in file_content and "GeometryFile" in file_content["Metaparameters"]
        if not has_fields:
            return False
        
        geometry_desc_file: str = file_content["Metaparameters"]["GeometryFile"]
        geometry_desc_file = geometry_desc_file.removesuffix(os.path.splitext(geometry_desc_file)[-1]) + ".desc"
        if not os.path.isabs(geometry_desc_file):
            geometry_desc_file = os.path.join(os.getcwd(), geometry_desc_file)
        return os.path.exists(geometry_desc_file) and os.path.isfile(geometry_desc_file) and os.path.getsize(geometry_desc_file) > 0 and "GeometryTransformations" in file_content

    @staticmethod
    def load_from(definition_file: str) -> "GeometrySampler":
        """
        Loads the geometry sampler from a definition file.
        
        :param definition_file: Path to the geometry definition file.
        :return: GeometrySampler instance.
        """
        file_content = json.load(open(definition_file, "r"))
        assert "GeometryTransformations" in file_content, "GeometryTransformations must be defined in the geometry definition file"
        assert "Metaparameters" in file_content and "GeometryFile" in file_content["Metaparameters"], "GeometryFile must be defined in the geometry definition file"
        
        geometry_desc_file: str = file_content["Metaparameters"]["GeometryFile"]
        geometry_desc_file = geometry_desc_file.removesuffix(os.path.splitext(geometry_desc_file)[-1]) + ".desc"
        if not os.path.isabs(geometry_desc_file):
            geometry_desc_file = os.path.join(os.getcwd(), geometry_desc_file)

        return GeometrySampler(
            geometry_desc_file=geometry_desc_file,
            object_tranformation_ranges=file_content["GeometryTransformations"]
        )

    @staticmethod
    def _find_mesh(geometry_desc: dict, name: str):
        for obj_name, parameters in geometry_desc.items():
            if obj_name == name:
                return parameters
            if isinstance(parameters, dict) and "Children" in parameters:
                found = GeometrySampler._find_mesh(parameters["Children"], name)
                if found is not None:
                    return found
        return None

    def modify_geometry_desc(self, geometry_desc: dict, target_obj_name: str, new_transformation: dict) -> dict:
        for obj_name, parameters in geometry_desc.items():
            if obj_name == target_obj_name:
                transform: dict = parameters.setdefault("Transform", {})
                for component, axes in new_transformation.items():
                    merged = transform.setdefault(component, {})
                    for axis in ("X", "Y", "Z"):
                        merged.setdefault(axis, 1.0 if component == "Scale" else 0.0)
                    merged.update(axes)
                return geometry_desc
            if "Children" in parameters:
                self.modify_geometry_desc(parameters["Children"], target_obj_name, new_transformation)
        return geometry_desc

    @staticmethod
    def _sample_ranges(transformations: dict, label: str) -> dict:
        """Draws one value per axis from the ranges of a {component: {axis: range}} dictionary."""
        transformation = deepcopy(transformations)
        for key in transformation.keys():
            for axis in transformation[key].keys():
                val_range = transformation[key][axis]
                if isinstance(val_range, (list, tuple)) and len(val_range) > 0:
                    val_range = val_range if len(val_range) >= 2 else [val_range[0], val_range[0]]
                    # Sample a random value from the range
                    if isinstance(val_range[0], int):
                        transformation[key][axis] = random.randint(val_range[0], val_range[1])
                    elif isinstance(val_range[0], float):
                        transformation[key][axis] = random.uniform(val_range[0], val_range[1])
                elif isinstance(val_range, (int, float)):
                    # If it's a single value, just use it
                    transformation[key][axis] = val_range
                else:
                    raise Exception(f"Invalid transformation range for {label} {key} {axis}: {val_range}. Must be a list of two values or a single value.")
        return transformation

    def _sample_transformation_per_object(self) -> dict:
        """
        Just draws a random sample for every mesh entry.
        Is called from sample_transformations.
        """
        return {obj_name: self._sample_ranges(ranges, obj_name) for obj_name, ranges in self.mesh_entries.items()}

    def _sample_group_translations(self) -> dict:
        """Draws one translation offset per group: {group: (meshes, {axis: offset})}."""
        return {name: (group["meshes"], self._sample_ranges({"Translation": group["Translation"]}, name)["Translation"])
                for name, group in self.group_entries.items()}

    def sample_transformations(self, new_geometry_desc_file: str):
        """
        Samples random transformations for the geometry objects based on the defined ranges.
        
        :param new_geometry_desc_file: Path to the new geometry description file.
        :return: None
        """
        with open(self.geometry_desc_file, "r") as f:
            content = json.loads(f.read())

        missing = [name for name in list(self.mesh_entries) + [m for g in self.group_entries.values() for m in g["meshes"]]
                   if self._find_mesh(content, name) is None]
        if missing:
            raise ValueError(f"GeometryTransformations name meshes that are not in {self.geometry_desc_file}: {missing}")

        for obj_name, transformation in self._sample_transformation_per_object().items():
            content = self.modify_geometry_desc(content, obj_name, transformation)

        for meshes, offset in self._sample_group_translations().values():
            for mesh in meshes:
                translation = self._find_mesh(content, mesh).setdefault("Transform", {}).setdefault("Translation", {})
                for axis in ("X", "Y", "Z"):
                    translation[axis] = float(translation.get(axis, 0.0)) + float(offset.get(axis, 0.0))

        content = json.dumps(content, indent=4)
        if os.path.exists(new_geometry_desc_file):
            os.remove(new_geometry_desc_file)
        with open(new_geometry_desc_file, "w") as f:
            f.write(content)


def read_patient_translation_from_desc(desc_path: str):
    """Return the patient object's (X, Y, Z) translation from a geometry description file, or None.

    Recursively searches for the object of Type "patient" (matched case-insensitively, like the simulation does;
    in legacy descriptions without a Type, the object flagged with "Patient": true) and reads its
    Transform.Translation. Missing axes default to 0.
    """
    with open(desc_path, "r") as f:
        desc = json.loads(f.read())

    def find_patient(objects: dict):
        for obj in objects.values():
            if not isinstance(obj, dict):
                continue
            if str(obj.get("Type", "patient" if obj.get("Patient") is True else "")).lower() == "patient":
                return obj
            children = obj.get("Children")
            if isinstance(children, dict):
                found = find_patient(children)
                if found is not None:
                    return found
        return None

    patient = find_patient(desc)
    if patient is None:
        return None
    translation = patient.get("Transform", {}).get("Translation", {})
    return (
        float(translation.get("X", 0.0)),
        float(translation.get("Y", 0.0)),
        float(translation.get("Z", 0.0)),
    )


def write_spectrum_file(src_file: str, out_path: str):
    if not os.path.exists(os.path.dirname(out_path)):
        try:
            os.makedirs(os.path.dirname(out_path))
        except FileExistsError:
            pass
        except Exception as e:
            LOGGER.warning(f"Could not create directory {os.path.dirname(out_path)} for field {os.path.basename(src_file)} -> {e}")
            raise e

    spectrum = torch.load(src_file, weights_only=True)

    energies = spectrum[0]
    fluence = spectrum[1]

    # write histogram to file; through a temporary file, as parallel processes may share the destination and a
    # simulation must never read a half-written spectrum
    tmp_path = f"{out_path}.{os.getpid()}.tmp"
    with open(tmp_path, "w") as f:
        f.write(f"Energy[eV]    Fluence[]")
        for i in range(len(energies)):
            f.write(f"\n{energies[i] * 1000}    {fluence[i]}")
    os.replace(tmp_path, out_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(prog="Calculate Radiation Field")
    parser.add_argument("--dest", default="Dataset", type=str, nargs=1, required=False, help="Destination for the field outputs")
    parser.add_argument("--fields", default=10, type=int, nargs=1, required=False, help="Number of fields to calculate")
    parser.add_argument("--Emin", default=1e+2, type=float, nargs=1, required=False, help="Emin in eV for the gamma particles radiation")
    parser.add_argument("--Emax", default=1e+5, type=float, nargs=1, required=False, help="Emax in eV for the gamma particles radiation")
    parser.add_argument("--particles", default=1.0, type=float, nargs=1, required=False, help="Maximum number of particles to simulate")
    parser.add_argument("--geometry", type=str, nargs=1, default='', required=False, help="Path to a geometry file (practically any format) where a material definition file is stored as well (*.vm)")
    parser.add_argument("--voxel_size", default=0.05, type=float, nargs=1, required=False, help="Dimension of the cubic voxels in m")
    parser.add_argument("--world_size", default=[1, 1, 1], type=float, nargs=3, required=False, help="Dimension of the rectangular world in m")
    parser.add_argument("--angular_resolution", default=[0, 0], type=int, nargs=2, required=False, help="Enables an extra layer that captures the angular distribution of the flux in each voxel.")
    parser.add_argument("--autosave_interval", default=1e7, type=float, required=False, help="Store each field every N photons while it is simulated (every save writes the whole file and pauses the scoring); 0 turns auto-saves off. Default 1e7.")
    parser.add_argument("--statistical_error_threshold", default=None, type=float, required=False, help="Stop a field early once the binary's estimate of the relative statistical error falls below this value. 0 (default) turns the early stop off, so every field gets exactly --particles photons. A 'StatisticalErrorThreshold' metaparameter in the definition sets it too.")
    parser.add_argument("--directional_lobes", default=0, type=int, required=False, help="Maximum number of von Mises-Fisher lobes per voxel (1-8, 0 = off), stored as layer 'vmf_lobes'. One value for the whole dataset, so every field has the same layer layout. A 'DirectionalLobes' metaparameter in the definition sets it too.")
    parser.add_argument("--vmf_join_mode", default=None, choices=VMF_JOIN_MODES, required=False, help="How joining channels treats the scatter channel's 'vmf_lobes': 'beam_lobe' (default) adds one narrow lobe per voxel pointing from the focal spot through the voxel and merges it with the scatter lobes by their shares of the voxel flux (joined layer: DirectionalLobes + 1 lobes); 'beam_lobe_merged' keeps DirectionalLobes lobes by reducing the scatter lobes and the beam lobe together by their flux shares (Runnalls' rule), so the beam keeps its own lobe where it carries a real share and voxels without direct beam keep all their scatter lobes; 'scatter_only' keeps the scatter lobes unchanged. A 'VMFJoinMode' metaparameter in the definition sets it too.")
    parser.add_argument("--join_channels", default=False, action="store_true", required=False, help="Post simulation join the direct_beam and scatter_field channels into a single per-primary field (removing the originals) to save memory. Flux is summed; the spectrum is combined flux-weighted per voxel.")
    parser.add_argument("--energy_res", default=1e+2, type=float, nargs=1, required=False, help="Energy resolution to use in eV for the sampling of new energies during dataset creation.")
    parser.add_argument("--binary", default="RadField3D.exe", type=str, nargs=1, required=False, help="Path to RadField3D Binary")
    parser.add_argument("--spectra", default=None, type=str, nargs=1, required=False, help="Path to a folder of a spectra dataset or a single spectrum that should be used. (Disables energy sampling)")
    parser.add_argument("--source_distance", default=1.0, type=float, nargs=1, required=False, help="Distance of the source to the geometry in m")
    parser.add_argument("--source_shape", default="cone", type=str, nargs=1, required=False, help="Shape of the source (cone, rectangle)")
    parser.add_argument("--source_angles", default=None, type=float, nargs=2, required=False, help="Source angles in degrees (phi, theta). If not set the angles will be randomly sampled.")
    parser.add_argument("--source_opening_angle", default='20.0', type=str, nargs='+', required=False, help="Opening angle of the source in degrees (One to two values depending on the source shape)")
    parser.add_argument("--clean", default=False, action="store_true", required=False, help="Clean the output radiation field before calculating it new. Otherwise append, if the fields are representing the same.")
    parser.add_argument("--bin_count", default=None, required=False, type=float, help="Optional: Define the number of energy bins to store for each fluence in each voxel. Defaults to match a bin width of 1 eV.")
    parser.add_argument("--sequence_file", default=None, type=str, nargs=1, required=False, help="Path to a sequence file that should be used. (Disables energy and angle sampling)")
    parser.add_argument("--path_length_weighting", default="on", choices=["on", "off"], required=False, help="With the linetracing tracer, weight every voxel a photon enters by its path length inside it (track-length estimate) instead of counting it once; default on")
    parser.add_argument("--tracer_algorithm", default="linetracing", type=str, nargs=1, required=False, help="Tracer algorithm to use (sampling, bresenham, linetracing); default linetracing")
    parser.add_argument("--dataset_definition", default=None, type=str, nargs=1, required=False, help="Path to a dataset definition file that should be used. (Overrides energy/angle7/source_distance/source_shape/source_opening_angle sampling, energy_resolution, ...)")
    parser.add_argument("--error_logs", default=None, type=str, nargs=1, required=False, help="Path to a folder where the error logs should be stored. Defaults to None which means console output only.")
    parser.add_argument("--cpu_count", default=-1, type=int, nargs=1, required=False, help="Number of CPU cores to use for the calculation. Defaults to -1 which means all available cores.")
    parser.add_argument("--random_names", default=False, action="store_true", required=False, help="Use random names for the output fields instead of numbered ones. This is useful if multiple dataset creation processes are running in parallel and independent from each other.")
    parser.add_argument("--debug", action="store_true", required=False, help="Enable debug mode which will print more detailed information about the dataset generation process.")

    subcommands = parser.add_subparsers(title="Subcommands", description="valid subcommands", help="")
    cluster_parser = subcommands.add_parser("cluster", help="Cluster mode")
    cluster_parser.add_argument("--generate_batch", action="store_true", help="Generate cluster batch files")
    cluster_parser.add_argument("--type", type=str, required=False, default=None, help="Type of the cluster system ('slurm')")
    cluster_parser.add_argument("--node_partition", default=None, type=int, nargs=2, required=False, help="Partition the node into a cluster of nodes. (Number of nodes, Node ID)")
    cluster_parser.add_argument("--node_initialization_batch_path", default=None, type=str, required=False, help="Path to a batch file that should be executed on the cluster nodes before the calculation starts")
    cluster_parser.set_defaults(cluster=True, namespace="cluster")

    args = parser.parse_args()

    USED_CPU_CORES: int = args.cpu_count[0] if isinstance(args.cpu_count, list) else args.cpu_count
    USE_RANDOM_NAMES: bool = args.random_names

    out_dir: str = args.dest[0] if isinstance(args.dest, list) else args.dest
    n_sample_fields: int = args.fields[0] if isinstance(args.fields, list) else args.fields
    Emin: float = args.Emin[0] if isinstance(args.Emin, list) else args.Emin
    Emax: Union[float, None] = None
    if "Emax" in args and args.Emax is not None:
        Emax = args.Emax[0] if isinstance(args.Emax, list) else args.Emax
    energy_range = [Emin, Emax]
    particles: float = args.particles[0] if isinstance(args.particles, list) else args.particles
    energy_resolution: float = args.energy_res[0] if isinstance(args.energy_res, list) else args.energy_res
    world_size: List[float] = args.world_size
    angular_resolution = args.angular_resolution
    voxel_size: float = args.voxel_size[0] if isinstance(args.voxel_size, list) else args.voxel_size
    geometry_file: str = args.geometry[0] if isinstance(args.geometry, list) else args.geometry
    binary_path: str = args.binary[0] if isinstance(args.binary, list) else args.binary
    spectra_path: str = args.spectra[0] if isinstance(args.spectra, list) else args.spectra
    if spectra_path is not None and not os.path.isabs(spectra_path):
        spectra_path = os.path.abspath(spectra_path)
    source_distance: float = args.source_distance[0] if isinstance(args.source_distance, list) else args.source_distance
    source_shape: str = args.source_shape[0] if isinstance(args.source_shape, list) else args.source_shape
    source_angles: List[float] = args.source_angles
    should_sample_angles = source_angles is None
    source_opening_angle = None
    debug_mode = args.debug
    STORE_ERROR_LOGS = args.error_logs[0] if isinstance(args.error_logs, list) else args.error_logs
    if STORE_ERROR_LOGS is not None:
        if not os.path.isabs(STORE_ERROR_LOGS):
            STORE_ERROR_LOGS = os.path.join(os.getcwd(), STORE_ERROR_LOGS)
    tracer_algorithm: str = args.tracer_algorithm[0] if isinstance(args.tracer_algorithm, list) else args.tracer_algorithm

    if debug_mode:
        LOGGER.setLevel(logging.DEBUG)
    else:
        LOGGER.setLevel(logging.INFO)

    if "source_opening_angle" in args and args.source_opening_angle is not None:
        source_opening_angle: str = ' '.join(args.source_opening_angle) if isinstance(args.source_opening_angle, list) else args.source_opening_angle

    # bin COUNT like the definition-file path; the sampling loop converts it to --energy-resolution
    bin_count: int = int(args.bin_count) if args.bin_count is not None else int(Emax / 1e+3)

    sequence_file: str = None
    if "sequence_file" in args and args.sequence_file is not None:
        sequence_file: str = args.sequence_file[0] if isinstance(args.sequence_file, list) else args.sequence_file

    dataset_definition_file: str = None
    if "dataset_definition" in args and args.dataset_definition is not None:
        dataset_definition_file: str = args.dataset_definition[0] if isinstance(args.dataset_definition, list) else args.dataset_definition

    cluster_node_partition = None
    cluster_type = None
    cluster_should_generate_batch = False
    cluster_node_initialization_batch_path = None

    if "cluster" in args and args.cluster:
        if "type" in args and args.type is not None:
            cluster_type = args.type
            if cluster_type not in ["slurm"]:
                raise Exception("Cluster type must be one of ['slurm']")
        if "node_partition" in args and args.node_partition is not None:
            cluster_node_partition = args.node_partition
        if "generate_batch" in args and args.generate_batch is not None:
            cluster_should_generate_batch = args.generate_batch
        if "node_initialization_batch_path" in args and args.node_initialization_batch_path is not None:
            cluster_node_initialization_batch_path = args.node_initialization_batch_path
        
        if cluster_should_generate_batch and cluster_type is None:
            raise Exception("Cluster type must be defined to generate batch files")


    opening_angle = source_opening_angle
    if opening_angle is None:
        opening_angle = (1, 30)
    elif isinstance(opening_angle, str):
        opening_angle = opening_angle.split(" ")
        if len(opening_angle) == 1:
            opening_angle = (float(opening_angle[0]), float(opening_angle[0]))
        elif len(opening_angle) == 2:
            opening_angle = (float(opening_angle[0]), float(opening_angle[1]))
        else:
            raise Exception("Opening angle must have one or two values")
    elif isinstance(opening_angle, list) or isinstance(opening_angle, tuple):
        if len(opening_angle) == 1:
            opening_angle = (opening_angle[0], opening_angle[0])
        elif len(opening_angle) == 2:
            opening_angle = (opening_angle[0], opening_angle[1])
        else:
            raise Exception("Opening angle must have one or two values")
    elif isinstance(opening_angle, float):
        opening_angle = (opening_angle, opening_angle)
    else:
        raise Exception("Opening angle must be a string, list, tuple or float")

    parameters: ParameterSelector = None
    
    if dataset_definition_file is not None and sequence_file is not None:
        raise Exception("Cannot use dataset definition and sequence file at the same time")
    
    if sequence_file is not None:
        parameters = ParameterSequence(sequence_file)
    
    if dataset_definition_file is not None:
        parameters = ParameterizedSampler.load_from(dataset_definition_file)

    geometry_sampler = None
    if dataset_definition_file is not None and GeometrySampler.can_load_from(dataset_definition_file):
        geometry_sampler = GeometrySampler.load_from(dataset_definition_file)

    # Post-simulation join of the direct_beam + scatter_field channels: enabled by --join_channels or by
    # a "JoinChannels": true metaparameter in the dataset definition.
    should_join_channels = bool(args.join_channels)
    if dataset_definition_file is not None:
        try:
            _definition_meta = json.load(open(dataset_definition_file, "r")).get("Metaparameters", {})
            should_join_channels = should_join_channels or bool(_definition_meta.get("JoinChannels", False))
        except Exception as e:
            LOGGER.warning(f"Could not read JoinChannels from dataset definition: {e}")

    # Directional lobes: one value for the whole dataset (never sampled per field), so all fields share the
    # same vmf_lobes layout — datasets load every field into the same layer memory layout.
    directional_lobes = int(args.directional_lobes)
    if dataset_definition_file is not None:
        _definition_lobes = json.load(open(dataset_definition_file, "r")).get("Metaparameters", {}).get("DirectionalLobes")
        if _definition_lobes is not None:
            if directional_lobes not in (0, int(_definition_lobes)):
                raise ValueError(f"--directional_lobes {directional_lobes} contradicts DirectionalLobes {_definition_lobes} of the dataset definition")
            directional_lobes = int(_definition_lobes)
    if not 0 <= directional_lobes <= 8:
        raise ValueError(f"The number of directional lobes must lie in [0, 8], got {directional_lobes}")

    # How joining treats the scatter lobes (the direct beam has none): one value for the whole dataset as well.
    vmf_join_mode = args.vmf_join_mode
    if dataset_definition_file is not None:
        _definition_mode = json.load(open(dataset_definition_file, "r")).get("Metaparameters", {}).get("VMFJoinMode")
        if _definition_mode is not None:
            if vmf_join_mode not in (None, _definition_mode):
                raise ValueError(f"--vmf_join_mode {vmf_join_mode} contradicts VMFJoinMode {_definition_mode} of the dataset definition")
            vmf_join_mode = _definition_mode
    vmf_join_mode = vmf_join_mode or "beam_lobe"
    if vmf_join_mode not in VMF_JOIN_MODES:
        raise ValueError(f"VMFJoinMode must be one of {VMF_JOIN_MODES}, got '{vmf_join_mode}'")

    # Early stop on the statistical error: off by default, so the photon count per field is the one requested.
    statistical_error_threshold = args.statistical_error_threshold
    if dataset_definition_file is not None:
        _definition_threshold = json.load(open(dataset_definition_file, "r")).get("Metaparameters", {}).get("StatisticalErrorThreshold")
        if _definition_threshold is not None:
            if statistical_error_threshold is not None and float(statistical_error_threshold) != float(_definition_threshold):
                raise ValueError(f"--statistical_error_threshold {statistical_error_threshold} contradicts StatisticalErrorThreshold {_definition_threshold} of the dataset definition")
            statistical_error_threshold = float(_definition_threshold)
    statistical_error_threshold = 0.0 if statistical_error_threshold is None else float(statistical_error_threshold)
    if statistical_error_threshold < 0.0:
        raise ValueError(f"The statistical error threshold must be >= 0, got {statistical_error_threshold}")

    # Patient translation is "on" when the GeometryTransformations sample a Translation for the patient;
    # only then is the applied translation captured into each field's dynamic metadata.
    patient_translation_enabled = geometry_sampler is not None and any(
        "Translation" in transforms for transforms in geometry_sampler.object_transformation_ranges.values()
    )

    # Seed from hostname and current datetime
    random.seed(hash(platform.node() + str(datetime.datetime.now().timestamp())))

    if parameters is None:
        params = [
            Parameter("energy", energy_range),
            Parameter("source_distance", (source_distance, source_distance)),
            Parameter("source_angle_phi", (0.0, 360.0) if should_sample_angles else (source_angles[0], source_angles[0])),
            Parameter("source_angle_theta", (0.0, 180.0) if should_sample_angles else (source_angles[1], source_angles[1])),
            Parameter("source_opening_angle", opening_angle if source_shape == "cone" else [f"{opening_angle[0]} {opening_angle[1]}"]),
            Parameter("source_shape", [source_shape]),
            Parameter("geometry", [geometry_file] if geometry_file != '' else []),
            Parameter("tracer_algorithm", [tracer_algorithm]),
            Parameter("bin_count", [bin_count]),
            Parameter("voxel_size", [voxel_size]),
            Parameter("particles", [particles]),
            Parameter("world_dim", [world_size]),
            Parameter("angular_resolution", [angular_resolution]),
            Parameter("world_material", ["Air"])
        ]
        if spectra_path is not None:
            params.append(Parameter("source_spectra", [spectra_path]))
        parameters = ParameterizedSampler(params, n_sample_fields, Emax)
    n_sample_fields = len(parameters)


    if not os.path.isabs(out_dir):
        out_dir = os.path.join(os.getcwd(), out_dir)
    if geometry_file != '' and not os.path.isabs(geometry_file):
        geometry_file = os.path.join(os.getcwd(), geometry_file)
    if not os.path.isabs(binary_path):
        binary_path = os.path.join(os.getcwd(), binary_path)
    if not os.path.exists(out_dir):
        try:
            os.makedirs(out_dir)
        except FileExistsError:
            pass
        except Exception as e:
            LOGGER.warning(f"Could not create directory {out_dir} -> {e}")
            raise e

    LOGGER.info(f"Start calculating {n_sample_fields} fields for dataset!")
    if cluster_node_partition is not None:
        LOGGER.info(f"Partitioning in cluster mode as node {cluster_node_partition[1]} of {cluster_node_partition[0]}")

    Emax = parameters.get_max_energy()

    preexisting_samples_max_nb = 0
    if not USE_RANDOM_NAMES:
        preexisting_samples = [f for f in os.listdir(os.path.join(out_dir, "fields")) if f.endswith(".rf3")] if os.path.exists(os.path.join(out_dir, "fields")) else []
        try:
            preexisting_samples = [int(f.removesuffix(".rf3")) for f in preexisting_samples]
            preexisting_samples_max_nb = (max(preexisting_samples) + 1) if len(preexisting_samples) > 0 else 0
        except:
            LOGGER.warning("Could not parse preexisting samples! Was not a standard dataset naming convention.")

        if cluster_node_partition is not None:
            parameters = [p for p in parameters]
            min_idx = cluster_node_partition[1] * (len(parameters) // cluster_node_partition[0])
            max_idx = (cluster_node_partition[1] + 1) * (len(parameters) // cluster_node_partition[0])
            max_idx = min(max_idx, len(parameters))
            if cluster_node_partition[1] + 1 >= cluster_node_partition[0]:
                max_idx = len(parameters)
            parameters = parameters[min_idx:max_idx]
            preexisting_samples_max_nb += min_idx

    cluster_batch_file_name = ""
    if cluster_should_generate_batch:
        cluster_batch_file_name = out_dir + ".sh"
        if os.path.exists(cluster_batch_file_name):
            os.remove(cluster_batch_file_name)

    if cluster_should_generate_batch:
        if cluster_type == "slurm":
            with open(cluster_batch_file_name, "w") as f:
                f.write("#!/bin/bash\n")
                f.write(f"#SBATCH --job-name={os.path.basename(out_dir)}\n")
                f.write(f"#SBATCH -o {os.path.basename(out_dir)}_%j.out\n")
                f.write(f"#SBATCH -e {os.path.basename(out_dir)}_%j.err\n")
                f.write("#SBATCH --ntasks-per-node=1\n")
                f.write(f"#SBATCH -N {cluster_node_partition[0]}\n")

                if cluster_node_initialization_batch_path is not None:
                    init_content = open(cluster_node_initialization_batch_path, "r").read()
                    f.write(init_content)
                    f.write("\n")
                f.write("\n")
        else:
            raise Exception(f"Cluster type {cluster_type} not supported")

    with Progress(SpinnerColumn(), *Progress.get_default_columns(), TimeElapsedColumn()) as progress:
        sampling_task = progress.add_task("Calculating field...", total=len(parameters))
        for nb_sample, sample_parameters in enumerate(parameters):
            spectra_path: Union[str, None] = None
            world_material = "Air"
            # turn of the C-arm structure (meshes of Type CArm) about the beam axis; the beam itself does not change
            psi = 0.0
            nb_sample += preexisting_samples_max_nb
            out_file_basename = str(uuid.uuid4()).replace('-', '') if USE_RANDOM_NAMES else f"{nb_sample:04d}"
            for param in sample_parameters:
                if param.name == "energy":
                    energy = param.value
                elif param.name == "source_distance":
                    source_distance = param.value
                elif param.name == "source_angle_phi":
                    phi = param.value
                elif param.name == "source_angle_theta":
                    theta = param.value
                elif param.name == "source_angle_psi":
                    psi = param.value
                elif param.name == "source_opening_angle":
                    source_opening_angle = param.value
                    # a fixed rectangle size may be given as a list [x, y]; the CLI expects "x y"
                    if isinstance(source_opening_angle, (list, tuple)):
                        source_opening_angle = " ".join(str(c) for c in source_opening_angle)
                elif param.name == "source_shape":
                    source_shape = param.value
                elif param.name == "source_spectra":
                    spectra_path = param.value
                elif param.name == "geometry":
                    geometry_file = param.value
                    if not os.path.isabs(geometry_file):
                        geometry_file = os.path.join(os.getcwd(), geometry_file)
                    geometry_desc_file = geometry_file.removesuffix(os.path.splitext(geometry_file)[-1]) + ".desc"
                    new_geometry_desc_file = os.path.join(out_dir, "geom_desc", f"{out_file_basename}.desc")
                    if not os.path.exists(os.path.dirname(new_geometry_desc_file)):
                        os.makedirs(os.path.dirname(new_geometry_desc_file))
                    if not os.path.exists(geometry_desc_file):
                        LOGGER.warning(f"No geometry description file found at {geometry_desc_file} — simulating without transforms/materials from a .desc.")
                        geometry_desc_file = None
                    elif geometry_sampler is None:
                        shutil.copyfile(geometry_desc_file, new_geometry_desc_file)
                        geometry_desc_file = new_geometry_desc_file
                    else:
                        geometry_sampler.sample_transformations(new_geometry_desc_file)
                        geometry_desc_file = new_geometry_desc_file
                    
                elif param.name == "tracer_algorithm":
                    tracer_algorithm = param.value
                elif param.name == "bin_count":
                    simulation_energy_resolution = int(Emax / param.value)
                elif param.name == "voxel_size":
                    voxel_size = param.value
                elif param.name == "particles":
                    particles = param.value
                elif param.name == "world_dim":
                    world_size = param.value
                elif param.name == "angular_resolution":
                    angular_resolution = param.value
                elif param.name == "world_material":
                    world_material = param.value
                else:
                    raise Exception(f"Parameter {param.name} was not recognized")   

            spec_args = []
            if spectra_path is not None:
                spec_file = ""
                spec_csv_file = None
                if os.path.isdir(spectra_path):
                    spec_files = [os.path.join(spectra_path, f) for f in os.listdir(spectra_path) if f.endswith(".spectrum")]
                    spec_file = spec_files[random.randint(0, len(spec_files) - 1)]
                elif spectra_path.endswith(".spectrum"):
                    spec_file = spectra_path
                elif spectra_path.endswith(".csv"):
                    spec_csv_file = spectra_path
                    energy = 0.0
                else:
                    raise Exception(f"Spectra file path was not valid: {spectra_path}")

                if spec_csv_file is None:
                    info_file = spec_file.removesuffix(".spectrum") + ".info"
                    if not os.path.exists(info_file):
                        raise Exception(f"Spec Info file not found: {info_file}")
                    info = json.loads(open(info_file, "r").read())

                    energy = float(info["energy"])

                    spec_csv_file = os.path.join(out_dir, "spectra", os.path.basename(spec_file).removesuffix(".spectrum") + ".csv")
                    write_spectrum_file(
                        src_file=spec_file,
                        out_path=spec_csv_file
                    )
                    info_target = os.path.join(out_dir, "spectra", os.path.basename(info_file))
                    if not os.path.exists(info_target):
                        shutil.copyfile(info_file, f"{info_target}.{os.getpid()}.tmp")
                        os.replace(f"{info_target}.{os.getpid()}.tmp", info_target)
                spec_csv_file = spec_csv_file.replace("\\", "/")
                spec_args = [
                    "--spectrum", spec_csv_file
                ]

            out_name = f"{out_file_basename}.rf3"
            progress.update(sampling_task, description=f"Calculating field: {out_name}...")
            out_path = os.path.normpath(os.path.join(out_dir, "fields", out_name))

            if not os.path.exists(os.path.dirname(out_path)):
                try:
                    os.makedirs(os.path.dirname(out_path))
                except FileExistsError:
                    pass
                except Exception as e:
                    LOGGER.warning(f"Could not create directory {os.path.dirname(out_path)} for field {out_name} -> {e}")
                    raise e

            if not args.clean:
                spec_args.append("--append")
            elif os.path.exists(out_path):
                LOGGER.warning(f"Field {out_name} already exists and should be cleaned. Skipping...")
                progress.update(sampling_task, advance=1)
                continue

            out_dir = out_dir.replace("\\", "/")
            out_path = out_path.replace("\\", "/")
            geometry_file = geometry_file.replace("\\", "/")
            binary_path = binary_path.replace("\\", "/")

            additional_options = []
            if USED_CPU_CORES > 0:
                additional_options.append("--cpu-count")
                additional_options.append(f"{USED_CPU_CORES}")

            geom_args = []
            if geometry_file != '':
                geom_args = ["--geom", geometry_file]
                if geometry_desc_file is not None and os.path.exists(geometry_desc_file):
                    geom_args += ["--geom-desc", geometry_desc_file]

            cmd_args = [
                        binary_path,
                        "--out", out_path,
                        "--max-energy", str(Emax),
                        "--source-phi", str(phi),
                        "--source-theta", str(theta),
                        "--source-psi", str(psi),
                        "--source-distance", str(source_distance),
                        "--world-dim", f"{world_size[0]} {world_size[1]} {world_size[2]}",
                        "--angular-resolution", f"{angular_resolution[0]} {angular_resolution[1]}",
                        "--particles", str(particles),
                        "--source-shape", source_shape,
                        "--voxel-dim", str(voxel_size),
                        "--energy-resolution", str(simulation_energy_resolution),
                        "--source-opening-angle", f"{source_opening_angle}",
                        "--tracing-algorithm", f"{tracer_algorithm}",
                        "--path-length-weighting", args.path_length_weighting,
                        *(["--directional-lobes", str(directional_lobes)] if directional_lobes > 0 else []),
                        "--statistical-error-threshold", str(statistical_error_threshold),
                        "--autosave-interval", str(int(args.autosave_interval)),
                        "--world-material", world_material
                    ] + additional_options + spec_args + geom_args

            LOGGER.debug(f"Running RadField3D with args: {cmd_args}")

            if cluster_should_generate_batch:
                err = None
                if cluster_type == "slurm":
                    with open(cluster_batch_file_name, "a") as f:
                        f.write("srun --exclusive --ntasks=1 --nodes=1 --no-requeue ")
                        f.write(" ".join(cmd_args))
                        f.write(" || true &\n")
                else:
                    raise Exception(f"Cluster type {cluster_type} not supported")
            else:
                out = subprocess.run(
                    cmd_args,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    cwd=out_dir
                )
                err = out.stderr
                stdout = out.stdout.decode()
                ret_code = out.returncode
                if ret_code == POSE_COLLISION_EXIT_CODE:
                    progress.update(sampling_task, advance=1)
                    LOGGER.info(f"Rejected {out_name}: the C-arm collides with the geometry in this pose (phi {phi}, theta {theta}, psi {psi}).")
                    if geometry_desc_file is not None and os.path.dirname(os.path.abspath(geometry_desc_file)) == os.path.abspath(os.path.join(out_dir, "geom_desc")):
                        os.remove(geometry_desc_file)
                    continue

            progress.update(sampling_task, advance=1)

            if isinstance(err, str) or isinstance(err, bytes):
                if isinstance(err, bytes):
                    err = err.decode()
                if len(err) > 0:
                    print(stdout)
                    LOGGER.error(f"\nwhile calculating {out_name}: '{err}'")
                    if STORE_ERROR_LOGS is not None:
                        if not os.path.exists(STORE_ERROR_LOGS):
                            os.makedirs(STORE_ERROR_LOGS)
                        error_path = os.path.join(STORE_ERROR_LOGS, f"{out_name}.log")
                        if os.path.exists(error_path):
                            os.remove(error_path)
                        with open(error_path, "w") as f:
                            f.write(err)
            if not cluster_should_generate_batch:
                if os.path.exists(out_path):
                    LOGGER.info(f"Field was written to -> [green]{out_path}[/]")

                    if patient_translation_enabled and geometry_desc_file is not None and os.path.exists(geometry_desc_file):
                        translation = read_patient_translation_from_desc(geometry_desc_file)
                        if translation is not None:
                            LOGGER.info(f"Recording patient translation {translation} m into the field metadata...")
                            add_patient_translation(out_path, translation)

                    if should_join_channels:
                        LOGGER.info("Joining direct_beam and scatter_field channels into a single per-primary field to save memory...")
                        join_rf3_file(out_path, vmf_join_mode=vmf_join_mode)

                    if mark_patient_overlap(out_path):
                        LOGGER.warning(f"The C-arm (image detector, tube or focal spot) overlaps the patient; marked the field with '{PATIENT_OVERLAP_KEY}' metadata.")
                else:
                    LOGGER.error(f"Field was not written to -> {out_path}")

        if cluster_should_generate_batch:
            if cluster_type == "slurm":
                with open(cluster_batch_file_name, "a") as f:
                    f.write("wait")
