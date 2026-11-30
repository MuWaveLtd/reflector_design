"""Preliminary offset-fed paraboloid geometry (Milligan Sec. 8-11, Eqs. 8-35..8-38, 8-48).
Feed half-angle to the rim is fixed at psi_e = 32 deg so the existing horn
(-18 dB CP taper at 32 deg) can be reused. Lower-rim clearance D' keeps the
horn out of the reflected beam."""
import math
from reflector_design.design.rfmath import LAM


def offset_design(D, clearance=0.10, psi_e_deg=32.0):
    H = clearance + D / 2
    t = math.tan(math.radians(psi_e_deg))
    # tan(psi_e) = 8 f D / (16 f^2 + 4 H^2 - D^2)  ->  16 t f^2 - 8 D f + t (4H^2 - D^2) = 0
    A, B, C = 16 * t, -8 * D, t * (4 * H * H - D * D)
    f = (-B + math.sqrt(B * B - 4 * A * C)) / (2 * A)
    psi0 = math.atan2(16 * f * H, 16 * f * f + D * D - 4 * H * H)
    psif = 2 * math.atan(H / (2 * f))
    psic = math.atan(2 * f / H)
    squint = math.asin(LAM * math.sin(psi0) / (4 * math.pi * f))
    z_lo = (H - D / 2) ** 2 / (4 * f)
    z_hi = (H + D / 2) ** 2 / (4 * f)
    # projected rim ellipse: major axis length in the plane of symmetry
    major = math.hypot(D, z_hi - z_lo)
    return dict(D=D, f=f, H=H, clearance=clearance, psi0_deg=math.degrees(psi0), psi_e_deg=psi_e_deg,
                feed_tilt_psif_deg=math.degrees(psif), rim_plane_psic_deg=math.degrees(psic),
                squint_deg=math.degrees(squint), squint_at_25m_cm=100 * 25 * math.tan(squint),
                rim_z_low=z_lo, rim_z_high=z_hi, rim_major_axis=major, rim_minor_axis=D)


if __name__ == "__main__":
    for D in (0.8, 0.9, 1.2):
        d = offset_design(D)
        print({k: round(v, 4) for k, v in d.items()})
