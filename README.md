# Creatadora v0.1.0

A security-oriented, dependency-free Python 3.10+ headless polygon modeling engine, originally developed under the working name Sculta Safe. Independent implementation of a small subset of Sculta's public modeling interface. Not a full CAD kernel, drop-in replacement or audited upstream fork. No upstream code or binaries are bundled. Upstream is GPL-3.0-or-later; any future derivative incorporating its code must comply with its license.

## Quick start

Use a trusted Python installation. No pip/npm installation, internet connection or compilation is required.

```sh
python3 -I sculta_safe.py eval examples/bracket.safe --out bracket.stl
python3 -m unittest -v
```

Output files must not already exist. Replace the output extension with .obj or .glb to generate those formats. The CLI reads an operator-selected script or stdin (-). Do not give untrusted agents arbitrary CLI arguments or shell access.

## MCP integration (local stdio only)

```json
{"mcpServers":{"creatadora":{"command":"/absolute/path/to/python3","args":["-I","/absolute/path/to/creatadora/sculta_safe.py","mcp"]}}}
```

Supports newline-delimited JSON-RPC 2.0, MCP protocol 2024-11-05, initialize, ping, tools/list and tools/call. Client compatibility has not been independently verified. Tools: eval(code), inspect(part?), tx(action, tag?), export(format, part?). Exports return base64 bytes rather than writing files. Save only in a trusted client.

## Language

```text
_base = box(80,40,8)
_upright = box(8,40,45) | move(-36,0,0)
_slot = box(18,12,12) | move(15,0,-2)
bracket = _base | union(_upright) | cut(_slot)
```

- Primitives: box(x,y,z), cylinder(radius,height[,segments]), sphere(radius[,segments]), torus(major,minor[,segments[,tube_segments]]).
- Transformations: move(x,y,z), scale(s) or scale(x,y,z), rotate(x,y,z) in degrees.
- union(other), cut(other), intersect(other) support axis-aligned box solids only.
- Names starting with underscore are excluded from whole-scene export.
- Geometry, STL and OBJ use millimeters; GLB uses meters and Y-up.
- Atomic evaluation; checkpoint, rollback, undo, reset. Four checkpoints and four history entries maximum.
- Mesh checks validate oriented edge incidence, vertex links, degeneracy, signed volume and bounds, not arbitrary self-intersections or fabrication safety.

## Security boundaries

No agent-controlled filesystem paths, external executable invocation, network server, asset imports, telemetry or automatic session logging. Numeric-only DSL with operation allowlists. Input JSON is bounded to 64 KiB and rejects duplicate keys and non-finite constants. Scene limits: 32 parts, 24,000 triangles, 64 statements, 16 pipeline stages, 96 curve segments, 64 CSG input boxes, 4,096 CSG grid cells, 8 MiB output. Oversized frames terminate the session. CLI creates new output files exclusively; parent directories must be operator-controlled. Use OS-level isolation, no secrets, no writable host mounts, no network and external CPU/memory/time limits for untrusted requests. Python and MCP host are trusted components.

## Limitations

No full upstream DSL compatibility, generalized curved CSG, STEP/3MF, rendering, WASM, browser/HTTP API, imports, Blender export or production-grade tenant isolation. Not guaranteed vulnerability-free. See SECURITY_AUDIT.md and TEST_RESULTS.txt. Independent export checks used trimesh, which is not a runtime dependency.

The implementation retains the original prototype module filename to preserve compatibility with the tested source. No license for the new code has been selected by the repository owner yet.
