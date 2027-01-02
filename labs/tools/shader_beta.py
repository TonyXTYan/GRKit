"""Runs a fragment shader of check_shader.mjs without a browser: scenes in as JSON, two floats a pixel out (β and θ), or as many as `parts` says, row by row from the
bottom. A scene may bring uniforms of its own in `set`, and textures in `more`."""

import base64
import json
import sys

import moderngl
import numpy as np

told = json.load(sys.stdin)
context = moderngl.create_standalone_context(backend="egl")
print("on", context.info["GL_RENDERER"], file=sys.stderr)
program = context.program(vertex_shader=told["vertex"], fragment_shader=told["fragment"])
size = tuple(told["size"])
target = context.framebuffer([context.texture(size, 4, dtype="f4")])
target.use()
corners = context.vertex_array(program, [])


def put(name, value):
    if name in program:  # a compiler leaves out what the test does not use
        program[name] = value


put("half_", tuple(told["half"]))
put("size", size)
put("straight", False)
put("grid", False)
put("side", (0.0, 1.0, 0.0))
put("table", 0)
put("band", 8)
put("patches", 9)  # of another kind than the rest, so nothing would be drawn with it on the unit of one of those
for scene in told["scenes"]:
    kept = []  # a texture that nobody holds is gone
    for name, value in scene.get("set", {}).items():
        put(name, [tuple(v) for v in value] if isinstance(value, list) and isinstance(value[0], list) else tuple(value) if isinstance(value, list) else value)
    for unit, (name, one) in enumerate(scene.get("more", {}).items(), 1):
        extra = context.texture((one["w"], one["h"]), one["parts"], base64.b64decode(one["data"]), dtype="f4", internal_format={1: 0x822D, 4: 0x881A}[one["parts"]] if one.get("soft") else None)
        extra.filter = (moderngl.LINEAR, moderngl.LINEAR) if one.get("soft") else (moderngl.NEAREST, moderngl.NEAREST)
        extra.repeat_x = one.get("round", False)
        extra.repeat_y = False
        extra.use(unit)
        kept.append(extra)
        put(name, unit)
    beta = np.asarray(scene["beta"], dtype="f4")
    table = context.texture((len(beta), 1), 1, beta.tobytes(), dtype="f4")
    table.filter = (moderngl.NEAREST, moderngl.NEAREST)
    table.use(0)
    put("rows", len(beta))
    put("edge", scene["edge"])
    put("hole", tuple(scene["hole"]))
    corners.render(moderngl.TRIANGLES, vertices=3)
    pixels = np.frombuffer(target.read(components=4, dtype="f4"), dtype="f4").reshape(-1, 4)
    sys.stdout.buffer.write(pixels[:, : told.get("parts", 2)].tobytes())
