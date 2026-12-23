//! Small frames pinned to the Node renderers' output (first-person demo `claude/dev` 31de541,
//! `tools/lensfan-render.mjs` and `tools/lensorbit-render.mjs`, Node 22): FNV-1a 64 of the little-endian f32
//! bytes. A change here means the port no longer reproduces Node bit for bit.

use grkit_render::optics::Model;
use grkit_render::table::Far;

fn fnv(data: &[f32]) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for x in data {
        for b in x.to_le_bytes() {
            h = (h ^ b as u64).wrapping_mul(0x100000001b3);
        }
    }
    h
}

#[test]
fn fan_frames_match_node() {
    assert_eq!(
        fnv(&grkit_render::fan::render(Model::Gr, 64, 48, Far::Rk4).data),
        0x8bafacbbaedd94e6
    );
    assert_eq!(
        fnv(&grkit_render::fan::render(Model::Patch, 64, 48, Far::Rk4).data),
        0x668a0da884cc6221
    );
}

#[test]
fn orbit_frames_match_node() {
    assert_eq!(
        fnv(&grkit_render::orbit::render(Model::Gr, 40, 24, 0, 24, Far::Rk4).data),
        0x822ce2baf04f9c61
    );
    assert_eq!(
        fnv(&grkit_render::orbit::render(Model::Patch, 40, 24, 0, 24, Far::Rk4).data),
        0xfe0f4aea93193034
    );
}
