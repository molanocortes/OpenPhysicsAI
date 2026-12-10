# Contract: surface tags on STL triangles (`openphysicsai-stl-tags/1`)

Owner: the platform session of GOALS.md G22 item 3 (branch `improve/tags`). Written 2026-10-08 before the first run of
its checks; it changes only by addition or by a dated amendment. A builder that writes tags (the propulsion
library's `build/propulsion solid`, or any other) follows it exactly; `geometry_import` enforces it.

Related: [docs/platform/README.md section 3](../platform/README.md#3-geometry-that-keeps-its-meaning) (the design and
its pass criteria), [docs/analysis.md](../analysis.md#surface-tags-selections-by-tag-and-values-that-vary-along-the-part)
(how tags are selected and how values vary along a part), `src/ctl/stltags.[ch]` (the sidecar), `src/geom/mesh.[ch]`
(the attribute field), `src/geom/repair.[ch]` (repair carrying tags).

## 1. Purpose

An STL file stores triangles and nothing about what they are. The program that builds a part often knows exactly what
each triangle is (the hot wall of a nozzle, a cooling channel, a ring, a cut plane) and loses it on export, so the
setup has to rebuild it by geometric classification. A surface tag carries that knowledge with the geometry: every
triangle of a binary STL holds a tag id in the 16-bit attribute field of its record, and a sidecar file beside the STL
names the ids.

## 2. The STL file

- A **binary** STL, little-endian: an 80-byte header (free text), a `uint32` triangle count N, then N records of 50
  bytes: the facet normal (3 `float32`), vertex 1, vertex 2, vertex 3 (3 `float32` each) and a `uint16` attribute.
- The attribute of record i is the **tag id** of triangle i: `0` means untagged, `1` to `65535` a tag named in the
  sidecar.
- The file is exactly 84 + 50 N bytes. (A file with bytes after its records is read, its trailing bytes ignored and
  reported, as for any STL.)
- An ASCII STL has no attribute field and cannot carry tags: a sidecar for an ASCII STL is refused.
- The facet normal field is never read: normals come from the vertex order, counter-clockwise seen from outside.

## 3. The sidecar

- **File name:** the STL's file name followed by `.tags.json`, in the same directory: `nozzle.stl` has the sidecar
  `nozzle.stl.tags.json`.
- **Content:** one UTF-8 JSON object with exactly these keys (no others):

| Key | Required | Value |
|---|---|---|
| `format` | yes | the string `"openphysicsai-stl-tags/1"` |
| `tags` | yes | an object with at least one entry; each key is a tag id written in decimal, `1` to `65535`, without sign, leading zeros or spaces; each value is the tag's name |
| `triangles` | yes | integer: N, the STL's triangle count |
| `stl_sha256` | no, recommended | 64 lowercase hexadecimal digits: the SHA-256 of the whole STL file as written |
| `generator` | no | free text: what wrote the file |
| `description` | no | free text |

- **Names** are 1 to 63 characters of `A-Z a-z 0-9 _ - . : /`, case-sensitive, and unique: two ids may not share a
  name. By convention `:` separates a kind from a part, so that a prefix selects a whole kind: `hot_wall:cowl`,
  `hot_wall:spike`, `channel:cowl`, `ring:base`, `cut:sector_a`; `{"tag_prefix": "channel:"}` then selects every
  channel.
- Every non-zero id that occurs in the STL must be named. Ids named but carried by no triangle are allowed and
  reported (a feature can vanish at a builder's resolution).
- A sidecar is at most 16 MB; every id from 1 to 65535 may be named.

## 4. Reading it (`geometry_import`)

- With `tags_file` the named sidecar is read and must exist. Without it, `NAME.stl.tags.json` beside the STL is read
  when it exists. `ignore_tags: true` imports the geometry without its sidecar.
- **Without a sidecar the attribute fields are not read as tags**: some writers store a colour there. The import then
  only counts the records whose attribute is not zero and says so in a warning.
- A sidecar is checked completely before the body exists. Each of these is refused with `INVALID_PARAMS` and a message
  that names the problem:

| Problem | The message says |
|---|---|
| not JSON, not an object, an unknown key | what was found, and the allowed keys |
| `format` missing or different | the expected string |
| `triangles` missing, not an integer of at least 1 | that it states the STL's triangle count |
| `triangles` differs from N | both counts: the sidecar belongs to another version of the file |
| `stl_sha256` present and different from the file's | both hashes (first 12 digits) |
| `tags` empty, an id key not 1 to 65535 in plain decimal | the key |
| a name invalid or missing | the id and what was given |
| two ids with one name | both ids and the name |
| the STL is ASCII | that tags need a binary STL |
| a triangle carries an id the sidecar does not name | how many triangles, the first one's index, the unknown ids |

  A `tags_file` that does not exist is `NOT_FOUND`; one outside the server's read roots is `PERMISSION_DENIED`.

## 5. What the engine keeps and does

- **Per triangle.** Each STL facet keeps its id; each triangle of the analysis surface carries the id of the facet it
  came from. Welding and the removal of degenerate and duplicate facets drop facets, they never re-tag one; of exact
  duplicates the first in file order is the one kept, with its own tag.
- **Stored with the project.** The sidecar is copied beside the project's copy of the STL
  (`inputs/NAME-<12 hex digits>.stl.tags.json`), its SHA-256 is recorded in `project.json` (`tags_file`,
  `tags_sha256` under the body's `source`), and `project_open` refuses a sidecar whose hash changed, as it refuses a
  changed STL.
- **Placement** (`geometry_place`) moves triangles, not their tags.
- **Repair** (`geometry_repair`): a kept facet keeps its tag; a facet that fills a hole takes the tag that owns the
  largest share of the hole's boundary by length (the tag of each boundary edge is that of the kept facet along it;
  untagged counts as id 0; ties go to the lower id). The repaired STL is written with the tags in its attribute fields
  and its own sidecar beside it: the same names, its own triangle count and SHA-256. The answer lists the tag areas
  before and after and the tags the filling facets took.
- **Reports.** `geometry_import`, `geometry_diagnostics` and `geometry_repair` give `diagnostics.surface_tags`: per tag
  its id, name, triangles and area (mm2, analysis surface), and the untagged rest. `surfaces_list` gives the same
  table, and per patch the area of each tag on it.
- **Selections.** `{"tag": NAME}` selects the triangles carrying that tag, `{"tag_prefix": PREFIX}` those whose tag
  name begins with PREFIX; both compose with `all`, `any`, `not` and every geometric term, in triangle and patch mode
  (patch mode takes whole patches by coverage, so use mode `triangle` for exactly the tagged triangles). A name that no
  tag of the body has is `NOT_FOUND`, with the body's tag names.

## 6. Writing it (a builder)

1. Give every triangle its tag id. The propulsion library's builder: every leaf of the signed-distance scene carries a tag, and a
   triangle takes the tag of the leaf that is active at its centroid (the leaf whose own distance equals the scene's
   distance there; on a tie, the leaf the scene names first). Triangles of no leaf are written with id 0.
2. Write the binary STL with each triangle's id in its record's attribute field (little-endian `uint16`).
3. Hash the file as written (SHA-256) and write the sidecar beside it, for example:

```json
{
  "format": "openphysicsai-stl-tags/1",
  "generator": "tools/propulsion.c solid",
  "triangles": 182340,
  "stl_sha256": "3f0c...64 hex digits...",
  "tags": {"1": "hot_wall:cowl", "2": "hot_wall:spike", "3": "channel:cowl", "4": "channel:spike", "5": "ring:base", "6": "cut:sector_a"}
}
```

In C, the record's attribute is written as `rec[48] = id & 0xff; rec[49] = id >> 8;`, and `src/ctl/stltags.c`
(`stltags_write`) writes a sidecar; `mesh_save_stl_attr` (`src/geom/mesh.c`) writes the STL.

## 7. Verification

The criteria are those of [docs/platform/README.md section 3](../platform/README.md#3-geometry-that-keeps-its-meaning)
(2026-10-08), checked in `tools/opstest.c` (section `== surface tags`), `tools/meshtest.c` (`TG` checks) and
`tools/tagsflow.py` (over MCP), all in `make test-fast`:

- (a) an STL with three tags written by the test imports with every tag's area equal to the writer's own sum within
  1e-12 relative;
- (b) after `geometry_repair` on a copy with duplicated vertices, degenerate and duplicate triangles, at least 99.9 %
  of the surviving area keeps its tag;
- (c) a tag selection maps to exactly the mesh faces that a triangle-list selection of the same triangles maps to;
- every refusal of section 4 is exercised, and tags survive `geometry_place`, `project_save` and `project_open`.
