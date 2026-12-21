# MutTile for UCSF ChimeraX

[中文说明](README.zh-CN.md)

Compare the density around corresponding residues across two or more structures. Select the structures already open in ChimeraX and pair each with its registered map. In the multi-site grid, each row is a structure and each column is a site. Every tile rotates and zooms around its own residue.

![Synthetic comparison of four models at two distant residues](docs/images/synthetic-grid.png)

The example uses locally generated peptide models and synthetic maps.

## Development and maintenance

Codex did most of the development work on MutTile. The maintainer has limited time for bug fixes. If you find a bug, you are welcome to fix it in your own copy or submit a pull request so others can use the fix.

## Install

Download the `.whl` file from this repository’s **Releases** page. In the **ChimeraX command line**, run the following, replacing the quoted argument with the path to the downloaded file. Paths may contain spaces.

```text
toolshed install "path/to/chimerax_muttile-0.4.0-py3-none-any.whl"
```

Open **Tools → General → MutTile** or **Tools → Volume Data → MutTile**. Both entries open the same panel. The panel uses Chinese for Chinese system UI locales and English otherwise.

The bundle is pure Python and uses the libraries included with ChimeraX. The supported test matrix is ChimeraX 1.11.1 and 1.12 on macOS. Windows and Linux have not been tested.

## Compare structures

1. Open your structures and density maps. Verify that each structure fits its own map.
2. In MutTile, select the structures, assign their maps and choose the reference. Several structures can share a map.
3. Enter a reference site such as `/A:120` and click **Add site**, then **Apply**. Use **Show all listed sites** with **Tile** to display several sites per structure.
4. Rotate and zoom as usual. The local surface is 60% transparent and uses the source map’s contour level and color. Missing sites keep their places in the grid.
5. Choose **Restore source scene** to return to the original view. Saving a ChimeraX session also restores the source scene. To keep an image of the grid, export an image while it is displayed.

For example, if structures #1 and #3 are paired with maps #2 and #4:

```text
muttile models #1,3 ref #1 maps #1=#2,#3=#4 site /A:120,/A:168 mode all radius 4 flank 3 mapRange 2.5
muttile next
muttile prev
muttile reset
muttile clear
```

| Option | Behavior |
| --- | --- |
| models, maps | Omit models to use all source structures. Give one explicit structure=map assignment per selected structure. |
| ref, site | Reference structure (by default, the first selected ID in numeric order) and comma-separated reference sites. Chain IDs, negative residue numbers and insertion codes are supported. |
| align, tile | Both default to true. Matchmaker aligns copies and carries the paired maps with them. With align false, supply prealigned structures and matching residue IDs. With tile false, compare in a shared reference frame. |
| mode | Use current for one site or all for every listed site. |
| radius | Select whole amino acids with any atom within 4 Å of any target-residue atom by default. This includes spatial neighbors from other chains. |
| flank | Extend each selected peptide segment by 3 residues at each end by default. Extension follows the same chain, including insertion codes, and stops at a backbone break or terminus. Use 0 to disable. |
| mapRange | Keep source-map voxels within 2.5 Å of any atom in the final selection by default. Values outside the zone are zero. |
| hbonds, contacts | Optional local interaction lines. Chain-break guides are hidden in the preview. |

Each populated site gets its own in-memory volume using the voxel mask from [ChimeraX volume zone](https://www.rbvi.ucsf.edu/chimerax/docs/user/commands/volume.html#zone) with `newMap true minimalBounds true`. Model IDs are assigned automatically. No intermediate MRC file is needed. To export a local map, use the preview volume’s ID with `save local.mrc models #ID` before restoring the scene.

MutTile logs residue correspondences so that you can check chain assignments and numbering changes. Different maps can have different noise levels and scales. Compare absolute intensities only after establishing comparable scaling and contours.

## Data and privacy

MutTile works with models and maps in the local ChimeraX session. The bundle has no telemetry, credentials, remote processing or upload code. Source model names, residue identifiers and map IDs appear in the local comparison and Log. Before sharing a screenshot, check both its visible labels and image metadata. ChimeraX can put the operating-system account name in the PNG Author and Copyright fields.

## Build and test

From the ChimeraX command line, run `devel build "path/to/source-folder"` to build the wheel from the checkout. For input-parser tests, run the following in a terminal at the repository root:

```sh
python -m unittest discover -s tests -p "test_*.py"
```

After installing the wheel, use a **separate empty ChimeraX session** for each integration script. Replace each sample path with its real path. The scripts construct their own local fixtures.

| ChimeraX command | Expected result |
| --- | --- |
| `runscript "path/to/tests/verify_menu.py"` | Both menu entries open one tool in GUI mode. |
| `runscript "path/to/tests/verify_chimerax.py"` | Prints MUTTILE_INTEGRATION_PASS for command, coordinate, contour and scene-restoration checks. |
| `runscript "path/to/tests/verify_multisite.py"` | Prints MUTTILE_4XN_PASS for a four-model grid with two sites more than 60 Å apart. |
| `runscript "path/to/tests/verify_zone.py"` | Checks residue selection across chains, gaps and insertions, then compares local voxels and an exported MRC against native volume zone. |
| `runscript "path/to/tests/demo.py"` | Opens an interactive two-model synthetic example. |

The coordinate transforms and site-mapping tolerances are documented in [SPEC.md](SPEC.md) (Chinese).

## License

MutTile is distributed under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE). UCSF ChimeraX is distributed separately under [its own license](https://github.com/RBVI/ChimeraX/blob/develop/License.md). The MutTile license grants no additional rights to ChimeraX.
