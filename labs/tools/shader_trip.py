"""Runs the fragment shaders of check_trip_shader.mjs without a browser: scenes in as JSON; nine floats a pixel out (what, when, frequency, direction, colour),
row by row from the bottom."""

import base64
import json
import sys

import moderngl
import numpy as np

told = json.load(sys.stdin)
context = moderngl.create_standalone_context(backend="egl")
print("on", context.info["GL_RENDERER"], file=sys.stderr)
size = tuple(told["size"])
target = context.framebuffer([context.texture(size, 4, dtype="f4")])
target.use()
programs = [context.program(vertex_shader=told["vertex"], fragment_shader=told[name]) for name in ("ends", "ways", "paint")]
corners = [context.vertex_array(program, []) for program in programs]
for unit, (name, one) in enumerate(told["stock"].items()):
    texture = context.texture((one["w"], one["h"]), one["parts"], base64.b64decode(one["data"]), dtype="f4")
    smooth = moderngl.LINEAR if name == "clouds" else moderngl.NEAREST
    texture.filter = (smooth, smooth)
    texture.repeat_y = False
    texture.use(unit)
    for program in programs:
        if name in program:
            program[name] = unit
for scene in told["scenes"]:
    pixels = []
    for name, one in scene.pop("more", {}).items():  # its own: numbers of 16 bits, between which the card reads by itself
        soft = context.texture((one["w"], one["h"]), 1, base64.b64decode(one["data"]), dtype="f4", internal_format=0x822D)
        soft.filter = (moderngl.LINEAR, moderngl.LINEAR)
        soft.repeat_y = False
        soft.use(len(told["stock"]))
        for program in programs:
            if name in program:
                program[name] = len(told["stock"])
    for program, corner in zip(programs, corners):
        for name, value in scene.items():
            if name in program:  # a compiler leaves out what a test does not use
                many = isinstance(value, list) and isinstance(value[0], list)
                program[name] = [tuple(w) for w in value] if many else tuple(value) if isinstance(value, list) else value
        corner.render(moderngl.TRIANGLES, vertices=3)
        pixels.append(np.frombuffer(target.read(components=4, dtype="f4"), dtype="f4").reshape(-1, 4)[:, :3])
    sys.stdout.buffer.write(np.concatenate(pixels, axis=1).tobytes())
