"""GIF encoding shared by the frequency-mode and trajectory animation dialogs.

Kept free of PySide6 so it can be regression-tested without stubbing Qt.
"""

try:
    from PIL import Image

    HAS_PIL = True
except ImportError:
    Image = None
    HAS_PIL = False

# GIF stores delays in whole centiseconds, and browsers play a delay under
# 2 cs at 10 cs, so 50 FPS is the fastest a GIF really plays.
MAX_GIF_FPS = 50
GIF_FPS_TOOLTIP = (
    "GIF frame delays are whole hundredths of a second; viewers play delays "
    f"under 20 ms slowly, so GIFs are limited to {MAX_GIF_FPS} FPS"
)


def frame_delay_ms(fps):
    """The GIF frame delay for *fps*: the nearest whole centisecond, at least 20 ms."""
    return max(20, round(100 / fps) * 10)


def encode_frames_to_gif(images, path, fps, transparent, use_hq):
    """Convert captured plotter screenshots into a GIF and write it to path."""
    duration = frame_delay_ms(fps)
    processed_images = []
    for img in images:
        if use_hq:
            if transparent:
                # Alpha preservation with adaptive palette
                alpha = img.convert("RGBA").split()[3]
                img_rgb = img.convert("RGB")
                # Quantize to 255 colors to leave room for transparency
                img_p = img_rgb.convert("P", palette=Image.Palette.ADAPTIVE, colors=255)
                # Set transparency
                mask = Image.eval(alpha, lambda a: 255 if a <= 128 else 0)
                img_p.paste(255, mask)
                img_p.info["transparency"] = 255
                processed_images.append(img_p)
            else:
                processed_images.append(
                    img.convert("P", palette=Image.Palette.ADAPTIVE, colors=256)
                )
        else:
            if transparent:
                processed_images.append(img.convert("RGBA"))
            else:
                processed_images.append(img.convert("RGB"))

    processed_images[0].save(
        path,
        save_all=True,
        append_images=processed_images[1:],
        duration=duration,
        loop=0,
        disposal=2,
    )
