"""Three-dimensional picture of a notched tensile test seen by a stereo pair, for slides and video.

    blender --background --python scripts/overview/setup_model.py -- --out DIR [--frames N] [...]

Lengths are millimetres of the real test: the specimen, the distance and the angle of the
cameras, the size of a 105 mm macro lens. The machine, the camera heads and the light are
simplified and belong to no brand. Writes `setup.png`, or `frame_0001.png` and so on for a slow
turn of the view, and `anchors.json` with the place of every named part in the picture (0 to 1
from the top left), so that labels are added outside Blender.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import bpy
import numpy as np
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Matrix, Vector

MM = 0.01  # Blender units for a millimetre


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--distance", type=float, default=663.0, help="projection centre to sheet, mm")
    parser.add_argument("--angle", type=float, default=11.55, help="stereo angle, degrees")
    parser.add_argument("--pull", type=float, default=30.0, help="between pull and rolling direction")
    parser.add_argument("--lean", type=int, default=1, help="1: up-left to down-right in the images, -1: mirrored")
    parser.add_argument("--width", type=float, default=45.0)
    parser.add_argument("--length", type=float, default=135.0)
    parser.add_argument("--thickness", type=float, default=1.5)
    parser.add_argument("--notch", type=float, default=11.0, help="radius")
    parser.add_argument("--free", type=float, default=85.0, help="length between the grips")
    parser.add_argument("--region", type=float, default=17.6, help="height of the measured region")
    parser.add_argument("--frames", type=int, default=0)
    parser.add_argument("--resume", action="store_true", help="keep the frames which exist")
    parser.add_argument("--samples", type=int, default=128)
    parser.add_argument("--size", type=int, nargs=2, default=(1920, 1080))
    parser.add_argument("--close", action="store_true", help="look at the specimen only")
    return parser.parse_args(sys.argv[sys.argv.index("--") + 1 :])


def material(name, color, rough=0.45, metal=0.0, glow=0.0, alpha=1.0):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*color, 1)
    b.inputs["Roughness"].default_value = rough
    b.inputs["Metallic"].default_value = metal
    b.inputs["Alpha"].default_value = alpha
    if glow:
        b.inputs["Emission Color"].default_value = (*color, 1)
        b.inputs["Emission Strength"].default_value = glow
    return m


def finish(o, m, bevel=0.0):
    o.data.materials.clear()
    o.data.materials.append(m)
    if bevel:
        b = o.modifiers.new("bevel", "BEVEL")
        b.width, b.segments, b.limit_method = bevel * MM, 3, "ANGLE"
    return o


def box(at, size, m, bevel=1.5, frame=None):
    bpy.ops.mesh.primitive_cube_add(size=1)
    o = bpy.context.object
    o.matrix_world = (frame or Matrix()) @ Matrix.Translation(Vector(at) * MM) @ Matrix.Diagonal((*(s * MM for s in size), 1))
    bpy.ops.object.transform_apply(location=False, rotation=False, scale=True)
    return finish(o, m, bevel)


def rod(a, b, radius, m, bevel=0.0, frame=None, sides=64):
    a, b = Vector(a) * MM, Vector(b) * MM
    if frame:
        a, b = frame @ a, frame @ b
    bpy.ops.mesh.primitive_cylinder_add(radius=radius * MM, depth=(b - a).length, vertices=sides)
    o = bpy.context.object
    o.matrix_world = Matrix.Translation((a + b) / 2) @ (b - a).to_track_quat("Z", "Y").to_matrix().to_4x4()
    if sides > 16:
        bpy.ops.object.shade_smooth_by_angle(angle=0.6)
    return finish(o, m, bevel)


def polygon(points, m, y=0.0):
    mesh = bpy.data.meshes.new("polygon")
    mesh.from_pydata([(x * MM, y * MM, z * MM) for x, z in points], [], [list(range(len(points)))])
    o = bpy.data.objects.new("polygon", mesh)
    bpy.context.collection.objects.link(o)
    return finish(o, m)


def outline(half_w, half_h, radius, steps=48):
    """Counter-clockwise outline of a strip with two round notches, cut at +-half_h."""
    top = math.asin(min(1.0, half_h / radius))
    angle = np.linspace(-top, top, steps)
    right = [(half_w - radius * math.cos(a), radius * math.sin(a)) for a in angle]
    left = [(-x, z) for x, z in reversed(right)]
    if half_h > radius:
        right = [(half_w, -half_h), *right, (half_w, half_h)]
        left = [(-half_w, half_h), *left, (-half_w, -half_h)]
    return right + left


def speckles(width, length, size=0.42, share=0.5, pixel=0.06):
    """Texture of the sheet: random black spots on white paint."""
    rng = np.random.default_rng(3)
    shape = int(length / pixel), int(width / pixel)
    kx, kz = np.fft.rfftfreq(shape[1], pixel), np.fft.fftfreq(shape[0], pixel)
    noise = np.fft.irfft2(np.fft.rfft2(rng.normal(size=shape)) * np.exp(-0.5 * (kx[None] ** 2 + kz[:, None] ** 2) * (2 * math.pi * size / 2.6) ** 2), shape)
    level = np.quantile(noise, 1 - share)
    grey = 0.86 - 0.83 / (1 + np.exp(-(noise - level) / (0.12 * noise.std())))
    image = bpy.data.images.new("speckles", shape[1], shape[0], float_buffer=False)
    image.pixels.foreach_set(np.dstack([grey, grey, grey, np.ones(shape)]).astype(np.float32).ravel())
    m = material("paint", (1, 1, 1), 0.7)
    nodes, links = m.node_tree.nodes, m.node_tree.links
    texture = nodes.new("ShaderNodeTexImage")
    texture.image = image
    place = nodes.new("ShaderNodeTexCoord")
    scale = nodes.new("ShaderNodeMapping")
    scale.inputs["Scale"].default_value = (1 / (width * MM), 1 / (length * MM), 1)
    scale.inputs["Location"].default_value = (0.5, 0.5, 0)
    order = nodes.new("ShaderNodeSeparateXYZ")
    plane = nodes.new("ShaderNodeCombineXYZ")
    links.new(place.outputs["Object"], order.inputs[0])
    links.new(order.outputs["X"], plane.inputs["X"])
    links.new(order.outputs["Z"], plane.inputs["Y"])
    links.new(plane.outputs[0], scale.inputs[0])
    links.new(scale.outputs[0], texture.inputs[0])
    links.new(texture.outputs[0], nodes["Principled BSDF"].inputs["Base Color"])
    return m


def camera_frame(centre: Vector) -> Matrix:
    """Axes of a camera: z towards the specimen, y up."""
    z = (-centre).normalized()
    x = z.cross(Vector((0, 0, 1))).normalized()
    y = x.cross(z)
    return Matrix.Translation(centre) @ Matrix((x, y, z)).transposed().to_4x4()


def main() -> None:
    a = arguments()
    a.out.mkdir(parents=True, exist_ok=True)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    steel = material("steel", (0.55, 0.56, 0.58), 0.28, 1.0)
    head = material("head", (0.34, 0.36, 0.39), 0.4, 0.75)
    alu = material("aluminium", (0.72, 0.73, 0.75), 0.35, 0.9)
    black = material("black", (0.018, 0.018, 0.02), 0.42)
    ring = material("rubber", (0.035, 0.035, 0.038), 0.75)
    red = material("camera", (0.32, 0.02, 0.03), 0.4, 0.3)
    glass = material("glass", (0.02, 0.03, 0.06), 0.03)
    blue = material("sight", (0.05, 0.07, 0.09), 1, 0, 0.0)
    fan = material("fan", (0.25, 0.32, 0.38), 1, 0, 0.0, 0.16)
    orange = material("region", (0.62, 0.02, 0.22), 1, 0, 0.5)
    green = material("rolling", (0.0, 0.38, 0.2), 1, 0, 0.5)
    lamp = material("lamp", (1, 0.97, 0.9), 1, 0, 9)
    floor = material("floor", (0.80, 0.81, 0.83), 0.9)

    # Specimen: front face at y = 0, cameras at negative y.
    points = outline(a.width / 2, a.length / 2, a.notch)
    n = len(points)
    mesh = bpy.data.meshes.new("specimen")
    mesh.from_pydata(
        [(x * MM, y * MM, z * MM) for y in (0, a.thickness) for x, z in points],
        [],
        [list(range(n)), list(range(2 * n - 1, n - 1, -1))] + [[i, i + n, (i + 1) % n + n, (i + 1) % n] for i in range(n)],
    )
    sheet = bpy.data.objects.new("specimen", mesh)
    bpy.context.collection.objects.link(sheet)
    finish(sheet, speckles(a.width, a.length))
    mesh.materials.append(steel)
    for face in mesh.polygons[1:]:
        face.material_index = 1
    region = outline(a.width / 2, a.region / 2, a.notch)
    for p, q in zip(region, region[1:] + region[:1]):
        rod((p[0], -0.35, p[1]), (q[0], -0.35, q[1]), 0.45, orange, sides=12)

    # Rolling direction, drawn on the lower part. In the images y points down, so lean 1 goes
    # from the top left to the bottom right.
    t = math.radians(a.pull)
    way = Vector((-a.lean * math.sin(t), 0, math.cos(t)))
    middle = Vector((0, -0.6, -(a.region / 2 + a.free / 2) / 2 - 1.5))
    ends = middle - way * 11, middle + way * 11
    rod(*ends, 0.8, green, sides=16)
    for end, s in ((ends[0], -1), (ends[1], 1)):
        bpy.ops.mesh.primitive_cone_add(radius1=2.3 * MM, depth=5 * MM, vertices=24)
        o = bpy.context.object
        o.matrix_world = Matrix.Translation((end + way * s * 2) * MM) @ (way * s).to_track_quat("Z", "Y").to_matrix().to_4x4()
        finish(o, green)

    # Heads of the machine, two columns, table and crosshead.
    for s in (1, -1):
        g = s * a.free / 2
        box((0, a.thickness / 2, g + s * 14), (62, 46, 28), steel, 3)
        rod((0, 0, g + s * 28), (0, 0, g + s * 58), 62, head, 4)
        rod((0, 0, g + s * 58), (0, 0, g + s * 150), 84, head, 5)
        rod((0, 0, g + s * 74), (0, 0, g + s * 82), 84.8, black)
        rod((0, 0, g + s * 150), (0, 0, g + s * 300), 34, steel)
        rod((-265, 40, -340), (-265, 40, 700), 34, steel) if s == 1 else rod((265, 40, -340), (265, 40, 700), 34, steel)
    box((0, 40, -a.free / 2 - 320), (720, 330, 60), head, 6)
    box((0, 40, a.free / 2 + 340), (680, 200, 100), head, 6)

    # Stereo pair: the right camera looks straight at the sheet, the left one across.
    d = a.distance * MM
    s = math.radians(a.angle)
    centres = {"straight": Vector((0, -d, 0)), "across": Vector((-d * math.tan(s), -d, 0))}
    corners = [(x, -0.3, z) for x, z in ((-region[0][0], -a.region / 2), (region[0][0], -a.region / 2), (region[0][0], a.region / 2), (-region[0][0], a.region / 2))]
    rail_z = -205
    for name, centre in centres.items():
        f = camera_frame(centre)
        # Lens of 126 mm, 78 mm wide; its projection centre lies near its middle.
        rod((0, 0, -58), (0, 0, 50), 36, black, 2, f)
        rod((0, 0, -8), (0, 0, 40), 38.5, ring, 1, f)
        rod((0, 0, 50), (0, 0, 66), 39, black, 1.5, f)
        rod((0, 0, 66), (0, 0, 66.6), 34, glass, 0, f)
        rod((0, 0, -72), (0, 0, -58), 24, steel, 1, f)
        box((0, 0, -104), (44, 40, 64), red, 2.5, f)
        box((0, 0, -139), (46, 42, 8), black, 1.5, f)
        rod((-9, 0, -142), (-9, 0, -160), 7, steel, 1, f)
        box((9, 0, -147), (13, 11, 12), material("plug", (0.02, 0.2, 0.6), 0.5), 1, f)
        # Plate and geared head on the bar.
        box((0, -30, -84), (62, 9, 104), black, 2, f)
        box((0, -46, -84), (48, 22, 60), black, 4, f)
        rod((-36, -62, -84), (36, -62, -84), 23, black, 3, f)
        rod((36, -62, -84), (52, -62, -84), 13, ring, 2, f)
        base = f @ Vector((0, -62 * MM, -84 * MM))
        bx, by = base.x / MM, base.y / MM
        rod((bx, by, -72), (bx, by, -140), 26, black, 4)
        rod((bx, by, -108), (bx, by - 58, -108), 13, ring, 2)
        rod((bx, by, -140), (bx, by, -168), 34, black, 3)
        box((bx, by, rail_z + 31), (104, 100, 10), alu, 1.5)
        # Lines of sight from the front of the lens to the corners of the measured region.
        front = f @ Vector((0, 0, 0))
        start = f @ Vector((0, 0, 67 * MM))
        tip = [front.lerp(Vector(c) * MM, (start - front).length / (Vector(c) * MM - front).length) for c in corners]
        if a.close:
            continue
        for p, c in zip(tip, corners):
            rod(p / MM, c, 0.75, blue, sides=12)
        mesh = bpy.data.meshes.new("fan")
        mesh.from_pydata([*tip, *(Vector(c) * MM for c in corners)], [], [[i, (i + 1) % 4, (i + 1) % 4 + 4, i + 4] for i in range(4)])
        o = bpy.data.objects.new("fan", mesh)
        bpy.context.collection.objects.link(o)
        finish(o, fan)
    rail_y = (base.y) / MM
    box((-60, rail_y, rail_z), (620, 90, 50), alu, 2)
    for z in (-12, 12):
        for side in (-1, 1):
            box((-60, rail_y + side * 45, rail_z + z), (621, 3, 8), head, 0)
    rod((-60, rail_y, rail_z - 25), (-60, rail_y, -340), 24, black, 2)
    box((-60, rail_y, rail_z - 45), (110, 90, 40), black, 5)

    # Light at the right, turned to the specimen.
    f = camera_frame(Vector((2.9, -3.9, 1.1)))
    box((0, 0, -45), (150, 105, 90), black, 5, f)
    box((0, 0, 2), (128, 84, 4), lamp, 1, f)
    for k in range(5):
        box((0, 0, -94 - 7 * k), (120, 84, 3), head, 0.5, f)
    rod((318, -425, 70), (318, -425, -340), 9, black)

    bpy.ops.mesh.primitive_plane_add(size=300, location=(0, 0, -3.5))
    finish(bpy.context.object, floor)

    scene = bpy.context.scene
    world = scene.world = bpy.data.worlds.new("world")
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs[0].default_value = (0.86, 0.88, 0.91, 1)
    world.node_tree.nodes["Background"].inputs[1].default_value = 0.75
    for place, power, size in (((-9, -13, 11), 1500, 7), ((9, -5, 9), 700, 5), ((0, 9, 9), 500, 6)):
        bpy.ops.object.light_add(type="AREA", location=place)
        light = bpy.context.object
        light.data.energy, light.data.size = power, size
        light.rotation_euler = (Vector((0, -2, 0)) - Vector(place)).to_track_quat("-Z", "Y").to_euler()

    bpy.ops.object.camera_add()
    eye = scene.camera = bpy.context.object

    def look(turn: float) -> None:
        """Behind the cameras, above and to one side; `turn` in degrees about the scene."""
        if a.close:
            place, target, eye.data.lens = Vector((-0.7, -4.0, 0.45)), Vector((0, 0, 0)), 72
        else:
            place, target, eye.data.lens = Vector((-7.2, -14.4, 5.6)), Vector((0.05, -3.7, -0.85)), 49
        place = target + Matrix.Rotation(math.radians(turn), 3, "Z") @ (place - target)
        eye.location = place
        eye.rotation_euler = (target - place).to_track_quat("-Z", "Y").to_euler()

    scene.render.engine = "CYCLES"
    devices = bpy.context.preferences.addons["cycles"].preferences
    for kind in ("OPTIX", "CUDA"):
        try:
            devices.compute_device_type = kind
            devices.get_devices()
        except TypeError:
            continue
        gpu = [x for x in devices.devices if x.type == kind]
        if gpu:
            for x in devices.devices:
                x.use = x.type == kind
            scene.cycles.device = "GPU"
            break
    scene.cycles.samples = a.samples
    scene.cycles.use_denoising = True
    scene.render.resolution_x, scene.render.resolution_y = a.size
    scene.view_settings.view_transform = "AgX"
    scene.view_settings.look = "AgX - Medium High Contrast"
    scene.view_settings.exposure = 0.35

    anchors = {
        "specimen": Vector((a.width / 2, 0, a.free / 2 - 6)) * MM,
        "region": Vector((0, 0, 0)),
        "rolling": middle * MM,
        "grip": Vector((-60, -60, a.free / 2 + 100)) * MM,
        "lower_grip": Vector((60, -60, -a.free / 2 - 100)) * MM,
        "straight": centres["straight"] + Vector((0.2, -1.0, 0.25)),
        "across": centres["across"] + Vector((-0.3, -1.0, 0.25)),
        "light": Vector((3.1, -4.1, 1.7)),
        "vertex": Vector((0, 0, 0)),
        "eye_straight": centres["straight"],
        "eye_across": centres["across"],
    }

    if a.frames:
        eye.data.shift_y = 0.075  # room for a caption at the top

    def places() -> dict:
        bpy.context.view_layer.update()
        out = {}
        for name, p in anchors.items():
            v = world_to_camera_view(scene, eye, p)
            out[name] = [round(v.x, 4), round(1 - v.y, 4)]
        return out

    record = {"distance": a.distance, "angle": a.angle, "pull": a.pull, "lean": a.lean, "frames": []}
    for k in range(max(1, a.frames)):
        part = k / max(1, a.frames - 1)
        part = part * part * (3 - 2 * part)
        look(-10 + 24 * part if a.frames else 0)
        scene.render.filepath = str(a.out / (f"frame_{k + 1:04d}.png" if a.frames else "setup.png"))
        record["frames"].append(places())
        if not (a.resume and Path(scene.render.filepath).exists()):
            bpy.ops.render.render(write_still=True)
    (a.out / "anchors.json").write_text(json.dumps(record))


main()
