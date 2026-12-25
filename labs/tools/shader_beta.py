"""Runs a fragment shader of check_shader.mjs without a browser: scenes in as JSON, two floats a pixel out (β and θ), row by row from the bottom."""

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
for scene in told["scenes"]:
    beta = np.asarray(scene["beta"], dtype="f4")
    table = context.texture((len(beta), 1), 1, beta.tobytes(), dtype="f4")
    table.filter = (moderngl.NEAREST, moderngl.NEAREST)
    table.use(0)
    put("rows", len(beta))
    put("edge", scene["edge"])
    put("hole", tuple(scene["hole"]))
    corners.render(moderngl.TRIANGLES, vertices=3)
    pixels = np.frombuffer(target.read(components=4, dtype="f4"), dtype="f4").reshape(-1, 4)
    sys.stdout.buffer.write(pixels[:, :2].tobytes())
