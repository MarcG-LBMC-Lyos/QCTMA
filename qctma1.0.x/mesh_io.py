# Partially AI generated
"""Format-independent mesh data and file adapters."""

import os
import re

import numpy as np

from rw_cdb import read_cdbfile, write_cdb_mat


class MeshData:
    """Element IDs, connectivity, node IDs and coordinates in file order."""

    def __init__(self, elems, connection_array, nodes, x, y, z):
        self.elems = elems
        self.connection_array = connection_array
        self.nodes = nodes
        self.x = x
        self.y = y
        self.z = z


class CdbAdapter:
    """Read an Ansys CDB mesh and write materials into its source file."""

    def read(self, path):
        elems, materials, nodes, x, y, z = read_cdbfile(path)
        return MeshData(elems[:, 0], elems[:, 1:], nodes, x, y, z)

    def write(self, source_path, save_path, mesh, matid, e_pool, density_pool, plastic_pool=None):
        if os.path.splitext(os.fspath(source_path))[1].lower() != ".cdb":
            raise ValueError("Writing a CDB requires a CDB source mesh.")
        write_cdb_mat(source_path, save_path, matid, e_pool, density_pool, plastic_pool=plastic_pool)


def _parse_line(line):
    """Separate an LS-DYNA keyword or data fields from its comment."""
    line = line.split("$", 1)[0].strip()
    if not line:
        return None, []
    if line.startswith("*"):
        return line.split(",", 1)[0].split()[0].upper(), []
    if "," in line:
        return None, [field.strip() for field in line.split(",")]
    return None, re.split(r"\s+", line)


def _records(lines):
    current_keyword = None
    title_pending = False
    title = ""
    for line_number, line in enumerate(lines):
        found_keyword, fields = _parse_line(line)
        if found_keyword:
            current_keyword = found_keyword
            title = ""
            title_pending = (found_keyword.endswith("_TITLE") or
                             found_keyword in ("*PART",))
            continue
        if current_keyword is None or not fields:
            continue
        if title_pending:
            title = line.split("$", 1)[0].strip()
            title_pending = False
            continue
        yield line_number, current_keyword, fields, title


def _parse_integers(values, descriptions, line_number):
    """Convert integer fields while reporting the field and source line on error."""
    numbers = []
    for value, description in zip(values, descriptions):
        try:
            numbers.append(int(value))
        except (TypeError, ValueError):
            raise ValueError("Invalid %s on LS-DYNA line %d: %r" %
                             (description, line_number + 1, value)) from None
    return numbers


class LsdynaAdapter:
    """Read and write single-file LS-DYNA keyword decks with solid elements."""

    _solid_keywords = ("*ELEMENT_SOLID", "*ELEMENT_SOLID_TITLE")

    def read(self, path):
        nodes = []
        x = []
        y = []
        z = []
        elems = []
        connectivity = []
        found_node_card = False

        with open(path, "r", errors="ignore") as stream:
            lines = stream.readlines()

        for line_number, keyword, fields, title in _records(lines):
            if keyword in ("*NODE", "*NODE_TITLE"):
                found_node_card = True
                if len(fields) < 5:
                    raise ValueError("Incomplete LS-DYNA node record on line %d." % (line_number + 1))
                nodes.extend(_parse_integers(fields[:1], ["node ID"], line_number))
                try:
                    x.append(float(fields[2].replace("D", "E").replace("d", "e")))
                    y.append(float(fields[3].replace("D", "E").replace("d", "e")))
                    z.append(float(fields[4].replace("D", "E").replace("d", "e")))
                except ValueError:
                    raise ValueError("Invalid node coordinates on LS-DYNA line %d." %
                                     (line_number + 1)) from None
            elif keyword in self._solid_keywords:
                if len(fields) < 6:
                    raise ValueError("Incomplete LS-DYNA solid element record on line %d." %
                                     (line_number + 1))
                elem_id = _parse_integers(fields[:1], ["element ID"], line_number)[0]
                node_fields = [value for value in fields[2:] if value]
                node_ids = _parse_integers(node_fields, ["node ID"] * len(node_fields), line_number)
                while node_ids and node_ids[-1] == 0:
                    node_ids.pop()
                if len(node_ids) not in (4, 8, 10, 20):
                    raise ValueError(
                        "LS-DYNA solid element %d has %d nodes; QCTMA supports 4-, 8-, 10- and 20-node solids." %
                        (elem_id, len(node_ids))
                    )
                elems.append(elem_id)
                connectivity.append(node_ids)

        if not found_node_card:
            raise ValueError("No *NODE card found in the LS-DYNA deck.")
        if not elems:
            raise ValueError("No supported *ELEMENT_SOLID card found in the LS-DYNA deck.")
        if len(set(len(row) for row in connectivity)) != 1:
            raise ValueError("Mixed LS-DYNA solid element node counts are not supported.")

        return MeshData(np.asarray(elems), np.asarray(connectivity), np.asarray(nodes),
                        np.asarray(x), np.asarray(y), np.asarray(z))

    def write(self, source_path, save_path, mesh, matid, e_pool, density_pool, plastic_pool=None):
        if os.path.splitext(os.fspath(source_path))[1].lower() != ".k":
            raise ValueError("Writing an LS-DYNA deck requires an .k source mesh.")
        if plastic_pool is not None:
            raise NotImplementedError("LS-DYNA plastic material output is not implemented.")
        if len(matid) != len(mesh.elems):
            raise ValueError("Number of material IDs does not match the number of mesh elements.")
        if len(e_pool) != len(density_pool):
            raise ValueError("Young's modulus and density pools must have the same length.")

        with open(source_path, "r", errors="ignore") as stream:
            lines = stream.readlines()

        parts = {}
        element_records = []
        material_ids = set()
        current_keyword = None
        material_record_pending = False
        material_title_pending = False
        # Find existing material IDs so generated materials do not overwrite them.
        for line_number, line in enumerate(lines):
            found_keyword, fields = _parse_line(line)
            if found_keyword:
                current_keyword = found_keyword
                material_title_pending = found_keyword.endswith("_TITLE")
                material_record_pending = found_keyword.startswith("*MAT_")
                continue
            if not material_record_pending or not current_keyword.startswith("*MAT_"):
                continue
            if not fields:
                continue
            if material_title_pending:
                material_title_pending = False
                continue
            try:
                material_ids.add(int(fields[0]))
            except ValueError:
                pass
            material_record_pending = False

        # Record the section and title of each part, and the original element order.
        for line_number, keyword, fields, title in _records(lines):
            if keyword in ("*PART", "*PART_TITLE"):
                if len(fields) < 3:
                    raise ValueError("Incomplete LS-DYNA *PART record on line %d." % (line_number + 1))
                pid, secid = _parse_integers(fields[:2], ["part ID", "section ID"], line_number)
                if pid in parts and parts[pid][0] != secid:
                    raise ValueError("Conflicting section IDs for LS-DYNA part %d." % pid)
                parts[pid] = (secid, title)
            elif keyword in self._solid_keywords:
                if len(fields) < 6:
                    raise ValueError("Incomplete LS-DYNA solid element record on line %d." %
                                     (line_number + 1))
                elem_id, pid = _parse_integers(fields[:2], ["element ID", "part ID"], line_number)
                element_records.append((line_number, elem_id, pid))

        source_elem_ids = [record[1] for record in element_records]
        if source_elem_ids != list(mesh.elems):
            raise ValueError("LS-DYNA solid element order or IDs changed since the mesh was loaded.")
        if len(element_records) != len(matid):
            raise ValueError("Number of material IDs does not match the number of LS-DYNA solid elements.")

        next_pid = max(parts.keys() or [0]) + 1
        next_mid = max(material_ids or {0}) + 1
        part_ids = {}
        material_map = {}
        rewritten_pids = {}
        # Each original part and assigned material needs its own new part.
        for (line_number, elem_id, pid), material_index in zip(element_records, matid):
            try:
                material_index = int(material_index)
            except (TypeError, ValueError):
                raise ValueError("Invalid material index for LS-DYNA element %d." % elem_id) from None
            if material_index < 1 or material_index > len(e_pool):
                raise ValueError("Material index for LS-DYNA element %d is out of range." % elem_id)
            if pid not in parts:
                raise ValueError("LS-DYNA element %d references part %d, which has no *PART card." %
                                 (elem_id, pid))
            key = (pid, material_index)
            if key not in part_ids:
                part_ids[key] = next_pid
                next_pid += 1
            rewritten_pids[line_number] = part_ids[key]
            if material_index not in material_map:
                material_map[material_index] = next_mid
                next_mid += 1

        output = []
        found_end = False
        for line_number, line in enumerate(lines):
            keyword, fields = _parse_line(line)
            if line_number in rewritten_pids:
                fields[1] = str(rewritten_pids[line_number])
                comment = "$" + line.split("$", 1)[1] if "$" in line else ""
                ending = "\n" if line.endswith(("\n", "\r")) else ""
                output.append(",".join(fields) + comment.rstrip("\r\n") + ending)
            elif keyword == "*END":
                output.extend(self._material_cards(e_pool, density_pool, material_map,
                                                   part_ids, parts))
                output.append(line)
                found_end = True
            else:
                output.append(line)
        if not found_end:
            output.extend(self._material_cards(e_pool, density_pool, material_map, part_ids, parts))

        with open(save_path, "w") as stream:
            stream.writelines(output)

    @staticmethod
    def _material_cards(e_pool, density_pool, material_map, part_ids, parts):
        output = []
        for material_index in sorted(material_map):
            output.extend([
                "*MAT_ELASTIC\n",
                "%d,%s,%s,0.3,0,0\n" %
                (material_map[material_index], density_pool[material_index - 1],
                 e_pool[material_index - 1]),
            ])
        for (source_pid, material_index), new_pid in sorted(
                part_ids.items(), key=lambda item: item[1]):
            secid, title = parts[source_pid]
            output.extend([
                "*PART\n",
                "QCTMA part %d (from %s)\n" % (new_pid, title or source_pid),
                "%d,%d,%d,0,0,0,0,0\n" %
                (new_pid, secid, material_map[material_index]),
            ])
        return output


_adapters = {".cdb": CdbAdapter(), ".k": LsdynaAdapter()}


def register_mesh_format(extension, adapter):
    """Register an adapter with read(path) and write(source_path, save_path, mesh, ...).

    The write method receives material IDs in mesh element order, followed by
    the Young's modulus and density pools and an optional plastic_pool keyword.
    """
    if (not isinstance(extension, str) or not extension.startswith(".") or
            len(extension) < 2 or os.path.splitext("mesh" + extension)[1] != extension or
            not extension[1:].isalnum()):
        raise ValueError("A mesh format extension must be a dot followed by letters or digits.")
    extension = extension.lower()
    if extension in _adapters:
        raise ValueError("A mesh adapter is already registered for %s." % extension)
    if not callable(getattr(adapter, "read", None)) or not callable(getattr(adapter, "write", None)):
        raise TypeError("A mesh adapter must provide read and write methods.")
    _adapters[extension] = adapter


def get_mesh_adapter(path):
    """Return the adapter for a path, or raise if the format is unsupported."""
    extension = os.path.splitext(os.fspath(path))[1].lower()
    try:
        return _adapters[extension]
    except KeyError:
        raise ValueError("Unsupported mesh format: %s" % (extension or "(no extension)")) from None
