"""The animation of the README: 304 frames drawn with Cairo, then joined in a GIF.

From the simulation: the attitude, the Sun direction, the position on the orbit and the two errors.
Decoration: the Earth and stars in the background, the colours, the solar cells and the camera beam.
"""

import math
import subprocess
import tempfile
from pathlib import Path

import cairo
import cv2
import imageio_ffmpeg
import numpy as np

import coastlines
import params

W, H, FPS = 960, 540, 18
# Parts of the run that are shown: start [s], end [s], time between two frames [s]
CLIPS = [(0, 40, 0.8), (1500, 1625, 2.5), (3600, 3850, 5), (5950, 7750, 20), (8200, 13938, 90)]
TEXT = {
    "Detumbling": "The coils brake the spin.",
    "Pointing": "The coils turn the camera to the Earth.",
    "Targeting": "The wheel and the coils hold the camera on the Earth.",
}

# Main view: camera in the orbital frame (x velocity, y away from the Sun, z towards the Earth)
CX, CY, SCALE = 300, 250, 500.0
VIEW = np.array([0.62, -0.80, -0.20]) / np.linalg.norm([0.62, -0.80, -0.20])
RIGHT = np.cross([0, 0, -1.0], VIEW)
RIGHT /= np.linalg.norm(RIGHT)
UP = np.cross(VIEW, RIGHT)
HALF = np.array([params.Lx, params.Ly, params.Lz]) / 2

# Small globe, seen from the Sun side
GX, GY, GR = 770, 262, 96
G_VIEW = np.array([math.cos(0.62), math.sin(0.62) * 0.8, 0.36])
G_VIEW /= np.linalg.norm(G_VIEW)
G_RIGHT = np.cross([0, 0, 1.0], G_VIEW)
G_RIGHT /= np.linalg.norm(G_RIGHT)
G_UP = np.cross(G_VIEW, G_RIGHT)


def project(v):
    """Points of the orbital frame [m] to pixels, with perspective."""
    v = np.asarray(v)
    zoom = SCALE / (1 - (v @ VIEW) * 0.55)
    return np.stack([CX + (v @ RIGHT) * zoom, CY - (v @ UP) * zoom], axis=-1)


def polygon(ctx, points, color, outline=None):
    ctx.move_to(*points[0])
    for p in points[1:]:
        ctx.line_to(*p)
    ctx.close_path()
    ctx.set_source_rgb(*color)
    if outline is None:
        ctx.fill()
        return
    ctx.fill_preserve()
    ctx.set_source_rgba(*outline)
    ctx.set_line_width(1.2)
    ctx.set_line_join(cairo.LINE_JOIN_ROUND)
    ctx.stroke()


def text(ctx, string, x, y, size, alpha=1.0, bold=False, align=0.0):
    ctx.select_font_face("Inter", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_BOLD if bold else cairo.FONT_WEIGHT_NORMAL)
    ctx.set_font_size(size)
    ctx.move_to(x - align * ctx.text_extents(string)[4], y)
    ctx.set_source_rgba(1, 1, 1, alpha)
    ctx.show_text(string)


def background():
    surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, W, H)
    ctx = cairo.Context(surface)
    ctx.set_source_rgb(0.035, 0.045, 0.08)
    ctx.paint()
    rng = np.random.RandomState(3)
    for x, y, r, alpha in np.c_[
        rng.rand(150) * W, rng.rand(150) * 430, rng.rand(150) * 1.1 + 0.4, rng.rand(150) * 0.6 + 0.25
    ]:
        ctx.arc(x, y, r, 0, 7)
        ctx.set_source_rgba(1, 1, 1, alpha)
        ctx.fill()
    radius, top = 1500, 458
    glow = cairo.RadialGradient(CX, top + radius, radius - 6, CX, top + radius, radius + 46)
    glow.add_color_stop_rgba(0, 0.45, 0.72, 1, 0.75)
    glow.add_color_stop_rgba(0.25, 0.30, 0.55, 0.95, 0.35)
    glow.add_color_stop_rgba(1, 0.2, 0.4, 0.9, 0)
    ctx.arc(CX, top + radius, radius + 46, 0, 7)
    ctx.set_source(glow)
    ctx.fill()
    sea = cairo.LinearGradient(0, top, 0, H)
    sea.add_color_stop_rgb(0, 0.20, 0.45, 0.80)
    sea.add_color_stop_rgb(1, 0.06, 0.17, 0.40)
    ctx.arc(CX, top + radius, radius, 0, 7)
    ctx.set_source(sea)
    ctx.fill()
    text(ctx, "Earth", CX, 520, 15, alpha=0.9, align=0.5)
    return surface


def land_mask():
    """Map of the land (255) and the sea (0), 8 pixels per degree."""
    mask = np.zeros((1440, 2880), np.uint8)
    for ring in coastlines.rings():
        lon, lat = np.degrees(np.unwrap(np.radians(ring[:, 0]))), ring[:, 1]
        if abs(lon[-1] - lon[0]) > 180:  # Antarctica goes around the pole
            lon, lat = np.r_[lon, lon[-1], lon[0]], np.r_[lat, -90, -90]
        inside = lon.min() >= -180.01 and lon.max() <= 180.01
        for shift in (0,) if inside else (-360, 0, 360):
            points = np.round(np.c_[(lon + 180 + shift) * 8, (90 - lat) * 8]).astype(np.int32)
            cv2.fillPoly(mask, [points], 255)
    return cv2.GaussianBlur(mask, (5, 5), 0)


def draw_satellite(ctx, A_LB, sun):
    """A_LB turns body axes into orbital axes; the body is the box of main.m."""

    def face(axis, side, u0=0.0, u1=1.0, v0=0.0, v1=1.0, lift=1.0):
        a, b = (i for i in range(3) if i != axis)
        corners = np.zeros((4, 3))
        corners[:, axis] = side * HALF[axis] * lift
        corners[:, a] = (2 * np.array([u0, u1, u1, u0]) - 1) * HALF[a]
        corners[:, b] = (2 * np.array([v0, v0, v1, v1]) - 1) * HALF[b]
        return project(corners @ A_LB.T)

    def beam():
        x, y, z = A_LB.T
        start = z * HALF[2]
        ring = [np.cos(p) * x + np.sin(p) * y for p in np.linspace(0, 2 * np.pi, 25)]
        fade = cairo.LinearGradient(*project(start), *project(start + 0.31 * z))
        fade.add_color_stop_rgba(0, 1, 0.80, 0.25, 0.22)
        fade.add_color_stop_rgba(1, 1, 0.80, 0.25, 0.03)
        for p, q in zip(ring[:-1], ring[1:]):
            end = start + 0.31 * z
            points = project(np.array([start + 0.018 * p, start + 0.018 * q, end + 0.055 * q, end + 0.055 * p]))
            ctx.move_to(*points[0])
            for point in points[1:]:
                ctx.line_to(*point)
            ctx.close_path()
            ctx.set_source(fade)
            ctx.fill()

    beam_behind = A_LB[:, 2] @ VIEW < 0
    if beam_behind:
        beam()
    for axis in range(3):
        for side in (1, -1):
            normal = A_LB[:, axis] * side
            if normal @ (VIEW / 0.55 - normal * HALF[axis]) <= 0:
                continue  # this face looks away from the viewer
            light = 0.42 + 0.58 * max(0, normal @ sun)

            def shade(*color):
                return tuple(min(1, c * light) for c in color)

            polygon(ctx, face(axis, side), shade(0.80, 0.82, 0.86), outline=(0.05, 0.06, 0.1, 0.9))
            if axis == 1 and side == -1:  # solar cells, towards the Sun
                for i in range(4):
                    for j in range(6):
                        u, v = 0.05 + i * 0.226, 0.035 + j * 0.156
                        polygon(ctx, face(axis, side, u, u + 0.21, v, v + 0.145, 1.002), shade(0.13, 0.27, 0.62))
            elif axis == 2 and side == 1:  # camera, towards the Earth
                p = np.linspace(0, 2 * np.pi, 28)
                lens = np.c_[0.032 * np.cos(p), 0.032 * np.sin(p), np.full(28, HALF[2] * 1.002)]
                polygon(ctx, project(lens @ A_LB.T), (0.06, 0.07, 0.1))
                polygon(ctx, project((lens * [0.6, 0.6, 1]) @ A_LB.T), (0.25, 0.38, 0.62))
            elif axis == 1:
                polygon(ctx, face(axis, side, 0.08, 0.92, 0.06, 0.48, 1.002), shade(0.62, 0.64, 0.70))
                polygon(ctx, face(axis, side, 0.08, 0.92, 0.52, 0.94, 1.002), shade(0.62, 0.64, 0.70))
            else:
                polygon(ctx, face(axis, side, 0.12, 0.88, 0.06, 0.94, 1.002), shade(0.70, 0.72, 0.77))
    if not beam_behind:
        beam()


def draw_globe(ctx, sim, k, mask):
    sun = np.array([1.0, 0, 0])
    ctx.arc(GX, GY, GR, 0, 7)
    sea = cairo.RadialGradient(GX + GR * (sun @ G_RIGHT), GY - GR * (sun @ G_UP), 5, GX, GY, GR * 1.5)
    sea.add_color_stop_rgb(0, 0.22, 0.48, 0.84)
    sea.add_color_stop_rgb(1, 0.05, 0.12, 0.30)
    ctx.set_source(sea)
    ctx.fill()

    # land: the map is read at the longitude and latitude of each pixel (rotation in steps of 2 deg)
    turn = params.theta_G0 + np.radians(round(np.degrees(params.wE * sim["t"][k]) / 2) * 2)
    size = 2 * GR + 4
    grid = (np.arange(size) - size / 2 + 0.5) / GR
    x, y = np.meshgrid(grid, -grid)
    r2 = x**2 + y**2
    P = x[..., None] * G_RIGHT + y[..., None] * G_UP + np.sqrt(np.clip(1 - r2, 0, 1))[..., None] * G_VIEW
    lon = (np.arctan2(P[..., 1], P[..., 0]) - turn + np.pi) % (2 * np.pi)
    lat = np.arcsin(np.clip(P[..., 2], -1, 1))
    map_x, map_y = lon / (2 * np.pi) * 2880, (np.pi / 2 - lat) / np.pi * 1440
    land = cv2.remap(
        mask, map_x.astype(np.float32), map_y.astype(np.float32), cv2.INTER_LINEAR, borderMode=cv2.BORDER_WRAP
    )
    alpha = land * np.clip((1 - np.sqrt(r2)) * GR, 0, 1) * 0.9
    light = 0.45 + 0.55 * np.clip(P @ sun, 0, 1)
    pixels = np.zeros((size, size, 4), np.uint8)
    for i, c in enumerate((110, 168, 128)):
        pixels[..., i] = (c * light * alpha / 255).astype(np.uint8)
    pixels[..., 3] = alpha.astype(np.uint8)
    image = cairo.ImageSurface.create_for_data(bytearray(pixels.tobytes()), cairo.FORMAT_ARGB32, size, size, size * 4)
    ctx.set_source_surface(image, GX - size / 2, GY - size / 2)
    ctx.paint()

    def on_globe(r_N):
        q = r_N / 6378.0
        px, py = q @ G_RIGHT, q @ G_UP
        return GX + GR * px, GY - GR * py, (q @ G_VIEW < 0) & (np.hypot(px, py) < 1)

    px, py, hidden = on_globe(sim["r_N"][: int(params.T * 5) + 1 : 200])
    ctx.set_line_width(1.6)
    for i in range(len(px) - 1):
        ctx.move_to(px[i], py[i])
        ctx.line_to(px[i + 1], py[i + 1])
        ctx.set_source_rgba(1, 1, 1, 0.12 if hidden[i] else 0.75)
        ctx.stroke()
    px, py, hidden = on_globe(sim["r_N"][k])
    ctx.arc(px, py, 6.5, 0, 7)
    ctx.set_source_rgba(1, 0.55, 0.2, 0.35 if hidden else 1)
    ctx.fill_preserve()
    ctx.set_source_rgba(1, 1, 1, 0.4 if hidden else 1)
    ctx.stroke()


def draw_frame(sim, t, speed, base, mask):
    k = int(round(t / 0.2))
    surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, W, H)
    ctx = cairo.Context(surface)
    ctx.set_source_surface(base)
    ctx.paint()

    ctx.set_source_rgba(1, 1, 1, 0.28)  # dashed line to the Earth
    ctx.set_line_width(1.4)
    ctx.set_dash([5, 6])
    ctx.move_to(CX, CY)
    ctx.line_to(CX, 468)
    ctx.stroke()
    ctx.set_dash([])
    A_LB = sim["A_BL"][k].T
    draw_satellite(ctx, A_LB, A_LB @ sim["S_B"][k])
    draw_globe(ctx, sim, k, mask)

    phase = "Detumbling" if t < sim["t_det"] else "Pointing" if t < sim["t_p3"] else "Targeting"
    text(ctx, phase, 28, 46, 27, bold=True)
    text(ctx, TEXT[phase], 28, 72, 15.5, alpha=0.78)
    text(ctx, f"Time since release: {int(t // 60)} min", W - 28, 42, 15.5, alpha=0.95, align=1)
    text(ctx, f"Playback speed: ×{speed}", W - 28, 65, 13.5, alpha=0.62, align=1)
    text(ctx, "Position on the orbit", GX, 132, 13.5, alpha=0.7, align=0.5)
    err, rate = sim["err"][k], sim["rate_err"][k] * 180 / np.pi
    text(ctx, "Pointing error", 640, 408, 13.5, alpha=0.7)
    text(ctx, f"{err:.0f}°" if err >= 10 else f"{err:.1f}°", 640, 439, 26, bold=True)
    text(ctx, "Rate error", 778, 408, 13.5, alpha=0.7)
    text(ctx, f"{rate:.1f} °/s" if rate >= 0.1 else f"{rate:.2f} °/s", 778, 439, 26, bold=True)
    surface.flush()
    return surface


def make_gif(sim, path):
    ffmpeg = imageio_ffmpeg.get_ffmpeg_exe()
    base, mask = background(), land_mask()
    with tempfile.TemporaryDirectory() as tmp:
        video = str(Path(tmp) / "frames.mkv")
        pipe = subprocess.Popen([ffmpeg, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "bgra", "-s", f"{W}x{H}",
                                 "-r", str(FPS), "-i", "-", "-c:v", "ffv1", video], stdin=subprocess.PIPE)  # fmt: skip
        for start, end, dt in CLIPS:
            for t in np.arange(start, end, dt):
                frame = draw_frame(sim, t, round(dt * FPS), base, mask)
                pipe.stdin.write(bytes(frame.get_data()))
        pipe.stdin.close()
        if pipe.wait() != 0:
            raise RuntimeError("ffmpeg could not write the frames")
        colours = ("scale=880:-2:flags=area,split[a][b];[a]palettegen=max_colors=160:stats_mode=full[p];"
                   "[b][p]paletteuse=dither=none:diff_mode=rectangle")  # fmt: skip
        subprocess.run([ffmpeg, "-y", "-loglevel", "error", "-i", video, "-vf", colours, "-loop", "0", str(path)], check=True)
