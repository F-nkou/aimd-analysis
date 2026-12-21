from pathlib import Path


def format_extxyz_header(
    lattice,
    properties: str = "species:S:1:pos:R:3",
    pbc: str = "T T T",
) -> str:
    """Build an extended-XYZ header line from a 9-value lattice string or sequence."""
    if isinstance(lattice, str):
        lattice_str = " ".join(lattice.split())
    else:
        lattice_str = " ".join(str(x) for x in lattice)

    return f'Lattice="{lattice_str}" Properties={properties} pbc="{pbc}"'


def add_pbc_to_xyz(
    input_path,
    output_path,
    lattice,
    properties: str = "species:S:1:pos:R:3",
    pbc: str = "T T T",
) -> int:
    """Insert PBC lattice headers into every frame of an XYZ file and return frame count."""
    in_path = Path(input_path)
    out_path = Path(output_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    header = format_extxyz_header(lattice=lattice, properties=properties, pbc=pbc)
    frames_written = 0

    with in_path.open("r", encoding="utf-8") as f_in, out_path.open("w", encoding="utf-8") as f_out:
        while True:
            atom_line = f_in.readline()
            if not atom_line:
                break

            stripped = atom_line.strip()
            if not stripped:
                continue

            n_atoms = int(stripped)
            comment_line = f_in.readline()
            if not comment_line:
                raise ValueError(f"Unexpected end of file after atom count {n_atoms} in {in_path}")

            f_out.write(f"{n_atoms}\n")
            f_out.write(f"{header}\n")

            for _ in range(n_atoms):
                coord_line = f_in.readline()
                if not coord_line:
                    raise ValueError(f"Unexpected end of file while reading {n_atoms} atoms in {in_path}")
                f_out.write(coord_line)

            frames_written += 1

    return frames_written