# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Carnegie CS14–CS18 native organogenesis plate, adapted from Waves 62 and 66."""
from collections import Counter, defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
from itertools import product
from math import cos, exp, pi, remainder, sin, sqrt
from pathlib import Path
from struct import unpack_from
from time import sleep
import json
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SYNTH = Path(r"C:\github\synth\target-prod\debug\synth.exe")
SYNTH_SHA = "8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04"
JOB = "EMBRYO-14-18"
PRODUCER = "w67-p2-embryo-cs14-cs18"
ASSET_IRI = "urn:qualia:anatomy:medical-atlas:development:embryo:human-embryo-cs14-to-cs18-pharyngeal-arches-optic-cup-mesonephric-ridge-and-digital-plate-skl2:r2"
SLUG = ASSET_IRI.split(":")[-2]
NS = "https://schema.qualiadb.org/medical-atlas#"
RIGHTS = "Copyright (c) 2026 Timothy Charles Holborn"
LICENSE = "CC BY-NC-ND 4.0"
LICENSE_IRI = "https://creativecommons.org/licenses/by-nc-nd/4.0/"
HEADER = f"# {RIGHTS}\n# {LICENSE} {LICENSE_IRI}\n"
RIGHTS_JSON = {"copyright": RIGHTS, "license": LICENSE, "licenseIri": LICENSE_IRI}
FRAGMENTS = ("pharyngeal-pouch-foregut-lumen","prosencephalic-mesencephalic-vesicle-lumen",
             "optic-cup-intraretinal-ventricle-lumen","intraembryonic-truncal-coelom")
CAVITIES = tuple(ASSET_IRI+"#"+x for x in FRAGMENTS)
WALL = ASSET_IRI+"#cs18-organogenesis-composite-wall"
ATTEMPT = os.environ.get("W67_P2_ATTEMPT","d")
RUN = HERE/"attempts"/ATTEMPT
GEOMETRY = RUN/"geometry"
SECTION_KEYS = ("midsagittal-pharyngeal-foregut","coronal-optic-otic-vesicles","axial-mesonephric-coelom")
PLANES = [
    ("oblique-pharyngeal-foregut",[sqrt(.5),sqrt(.5),0,-.021*sqrt(.5)],0,"Oblique pharyngeal foregut and pouch space"),
    ("coronal-prosencephalic-mesencephalic",[0,0,1,-.00137],1,"Posterior coronal plane through the connected forebrain and midbrain vesicle space"),
    ("coronal-unilateral-optic-intraretinal-cleft",[0,0,1,-.0166],2,"Registered coronal optic intraretinal cleft beside the lens-facing cup"),
    ("axial-mesonephric-coelom",[0,1,0,.0054],3,"Exact axial mesonephric and truncal coelomic section"),
]
EXACT = {"midsagittal-pharyngeal-foregut":[1,0,0,0],"coronal-optic-otic-vesicles":[0,0,1,-.018],
         "axial-mesonephric-coelom":PLANES[3][1]}
GEOM_ROLES = ("embryo","foregut","brain","coelom","optic_slit","lens","otic","right_ridge","left_ridge")
TARGETS = ((0,.020,.016),(0,.049,.003),(.0111,.043,.0166),(0,-.0054,.013))

def heartbeat():
    pass

def bump(v,width):
    return exp(-(v/width)**2)

def angular(a,b,width):
    return bump(remainder(a-b,2*pi),width)

def ring(y,x,z,rx,rz,size=64,scale=1,relief=None,phase=0):
    pts=[]
    for index in range(size):
        a=-2*pi*index/size+phase
        dx,dz=relief(a) if relief else (0,0)
        pts.append((scale*(x+rx*sin(a)+dx)*.001,scale*y*.001,scale*(z+rz*cos(a)+dz)*.001))
    return pts

def spine():
    return [
        (-37,16,.92,.95),(-35,16.8,2.4,2.1),(-32,16.9,5.3,4.6),(-28,15.1,7.8,5.6),
        (-25,11.5,10.9,7.8),(-22,7.8,13.1,9.2),(-19,5.4,14.1,10.1),
        (-16,4.5,15.1,10.7),(-13,4.4,15.2,11.9),(-10,4.0,15.3,13.7),
        (-7,4.1,15.9,15.0),(-4,4.5,16.4,17.1),(-1,5.6,16.6,17.9),(2,6.1,16.9,17.0),
        (5,6.2,17.3,17.0),(8,6.5,17.0,16.6),(11,7.0,16.6,15.5),
        (13,7.0,16.1,14.7),(15,7.4,16.0,14.6),(17,8.1,15.7,14.8),
        (19,8.0,15.5,15.0),(21,8.3,15.0,15.2),(23,8.2,15.0,15.4),
        (25,8.3,15.9,16.2),(27,8.4,16.7,17.1),(29,8.4,17.8,18.3),
        (31,8.3,19.6,19.9),(33,8.4,20.8,21.0),(35,8.1,22.4,22.5),
        (37,7.6,24.2,23.5),(39,6.8,25.2,24.7),(41,5.8,25.7,25.7),
        (43,4.6,25.4,26.5),(45,3.5,25.2,26.4),(47,2.8,24.8,26.4),
        (50,2.0,24.0,25.7),(53,1.3,22.6,24.9),(56,1.0,20.7,23.2),
        (59,.6,18.2,20.7),(62,.4,15.9,18.2),(65,.1,12.0,14.6),
        (68,-.1,7.2,9.7),(70,-.35,3.9,5.0),(71,-.4,1.5,2.0),(71.5,-.4,1.04,1.24),
    ]

def embryo(stage):
    relative=(stage-14)/4
    scale=(.43,.55,.67,.80,1.0)[stage-14]
    pts=[]
    for y,z,rx,rz in spine():
        axis_z=z+(1-relative)*(4.0*bump(y+18,22)+2*bump(y-45,20))
        s=1+(1-relative)*(.085*bump(y-47,19)-.06*bump(y+2,23))
        def relief(a):
            dx=dz=0
            for direction in (-1,1):
                upper=angular(a,direction*.91,.37)
                lower=angular(a,direction*.94,.43)
                arm_root=(3+3.2*relative)*bump(y-6.5,8.6)
                hand=(3+10.8*relative)*bump(y+1.8,5.35)
                leg_root=(2.6+5.4*relative)*bump(y+18.7,7.4)
                foot=(1.8+6.9*relative)*bump(y+23.3,4.75)
                fingers = 0
                if stage>=16:
                    fingers = (stage-15)*.58*bump(y+1.1,4.8)*cos(1.63*y+direction*.17)
                toes = .95*bump(y+23,3.8)*cos(1.48*y) if stage==18 else 0
                dx += direction*(upper*(arm_root+hand+fingers)+lower*(leg_root+foot+toes))
                dz += upper*(2.4*arm_root+3.0*hand)/4.5+lower*(leg_root+foot)*.50
                arch_positions=(26.3,22.1,18.3,14.6)
                for index,center in enumerate(arch_positions):
                    prominence=(3.0-.40*index)*(1-relative*(.22+.23*index))
                    arch=angular(a,direction*(.66+index*.085),.33)*bump(y-center,1.40)
                    dx += direction*arch*prominence*.60
                    dz += arch*prominence
                orbital=bump(y-42.0,3.2)*angular(a,direction*1.02,.27)
                dx+=direction*2.25*orbital
                dz+=2.1*orbital
                auricular=bump(y-34.2,4)*angular(a,direction*1.50,.24)
                dx+=direction*(1.2+2.0*relative)*auricular
                dz+=.65*auricular
            dz += 4.0*bump(y-3.5,7.8)*angular(a,0,.73)
            dz += (1.25+1.35*relative)*bump(y-42.5,5.0)*angular(a,0,.27)
            dz -= 1.2*bump(y-35.8,1.35)*angular(a,0,.43)
            return dx,dz
        pts.append(ring(y,0,axis_z,rx*s,rz*s,scale=scale,relief=relief,phase=.0287))
    return pts

def longitudinal(rows,shape=None,size=56):
    return [ring(y,x,z,rx,rz,size=size,relief=(None if shape is None else lambda a,y=y:shape(y,a)))
            for y,x,z,rx,rz in rows]

def foregut():
    values=[(10,0,19,1.4,1.9),(12.5,0,19.4,2.3,2.8),(15,0,19.8,3.2,3.8),
            (17.5,0,20,4.9,4.2),(19.5,0,20.5,6.1,4.5),(21.5,0,21,7.2,4.55),
            (23,0,21.5,6.2,4.5),(25,0,21.8,6.6,4.1),(27,0,22.1,5.2,3.85),
            (29,0,22.1,3.5,3.1),(30.5,0,22,1.65,1.8)]
    def pouches(y,a):
        branch=sum(bump(y-center,.80)*amp for center,amp in ((16.2,.7),(19.5,1.65),(21.7,2.2),(25.0,1.6)))
        return branch*(angular(a,pi/2,.43)-angular(a,-pi/2,.43)),0
    # ring() samples negative angular handedness; radii remain centered.
    return longitudinal([(y,x,z-4.65,rx,rz) for y,x,z,rx,rz in values],pouches)

def brain():
    return longitudinal([(34,0,-.8,1.5,1.6),(36,0,-.8,3.35,3.4),(39,0,-.3,5.2,4.7),
           (42,0,.6,6.3,5.5),(45,0,1.8,7.6,6.2),(48,0,3.3,9.6,6.6),
           (51,0,4.7,10.8,6.7),(54,0,5.6,11.4,6.75),(57,0,6.7,10.7,6.05),
           (60,0,7.3,8.7,5.5),(63,0,7.7,6.2,4.2),(65,0,7.4,3.5,2.65),(66.6,0,7.1,1.45,1.4)])

def coelom():
    values=[(-18,0,12.8,2.1,2.1),(-15.5,0,13.7,4.9,4.4),(-12.4,0,14.3,7.4,5.7),
            (-9.5,0,15.0,9.5,6.1),(-6.3,0,15.4,10.0,6.35),(-3.3,0,15.5,10.2,6.4),
            (0,0,15.5,9.25,6.3),(3,0,15.1,7.2,5.45),(5.2,0,14.9,4.4,4.0),
            (6.9,0,14.3,2.2,2.2)]
    def dorsal_ridges(y,a):
        amp=1.55*bump(y+6,8.5)
        z=amp*(angular(a,2.47,.37)+angular(a,-2.47,.37))
        return 0,z
    return longitudinal([(y,x,z-3.60,rx,rz) for y,x,z,rx,rz in values],dorsal_ridges)

def rotate_eye(rings,cx=15.7,cy=43,cz=16.6):
    # Relocalizes the unit's long axis to face laterally. The positive determinant
    # keeps each native loft consistently oriented.
    return [[((cx+y*1000)*.001,(cy-x*1000)*.001,(cz+z*1000)*.001) for x,y,z in row] for row in rings]

def optic_slit():
    # Finite intraretinal cleft follows a shallow closed crescent between
    # opposing retinal layers, with the cup and lens facing +X.
    radii=[.018,.055,.11,.19,.29,.40,.54,.66,.77,.87,.94,.972]
    def center(r):
        return -4.65+4.0*r*r
    def spread(r):
        return 1.02-.24*r*r
    rows=[]
    def row(r,y):
        return ring(y,0,0,5.85*r,5.55*r,size=56)
    rows.extend(row(r,center(r)+spread(r)) for r in radii)
    for i in range(1,6):
        angle=pi*i/6
        r=.972+.028*sin(angle)
        rows.append(row(r,center(r)+spread(r)*cos(angle)))
    rows.extend(row(r,center(r)-spread(r)) for r in reversed(radii))
    # ring() uses the longitudinal positive orientation; a disk that travels
    # clockwise in the radial profile requires reversed station order.
    return rotate_eye(list(reversed(rows)))


def sensory_tissue():
    cup = longitudinal([(-6.8,0,0,.7,.75),(-6.1,0,0,2.6,2.7),(-5.1,0,0,4.65,4.8),
        (-3.7,0,0,6.1,6.13),(-2,0,0,7.0,6.9),(0,0,0,7.1,6.98),(1.5,0,0,6.75,6.55),
        (2.0,0,0,6.30,6.18),(2.35,0,0,5.45,5.29),(2.0,0,0,4.65,4.5),
        (1.05,0,0,4.4,4.25),(-.2,0,0,4.15,3.95),(-.8,0,0,2.6,2.45),(-1.28,0,0,.85,.79)],size=56)
    lens = longitudinal([(-4.5,0,0,.33,.33),(-3.7,0,0,1.6,1.5),(-2.5,0,0,2.5,2.3),
        (-1.0,0,0,3.0,2.84),(0.5,0,0,2.65,2.6),(1.45,0,0,1.75,1.55),(1.9,0,0,.32,.32)],size=48)
    otic = longitudinal([(25,17,4.7,1.12,1.38),(26.8,17,4.8,2.15,2.45),(29,17.4,5.4,3.15,3.23),
        (31.3,17.5,5.75,3.47,3.48),(33.3,17.2,5.9,2.7,2.95),(35.6,16.8,6.15,1.52,1.75),
        (37.3,16.6,6.65,.68,.74)],size=48)
    return {"optic_cup":rotate_eye(cup),"lens":rotate_eye(lens,cx=21.1),"otic":otic}

def ridges():
    ypoints=[(-15.2,5.9,9.4,.75,.75),(-12.5,6.0,9.5,1.45,1.37),(-9.5,6.1,9.7,1.86,1.53),
             (-6.4,6.2,10.2,2.15,1.62),(-3.5,6.3,10.1,2.10,1.66),(-.7,6.2,10,1.7,1.33),
             (2.1,6.1,10.4,1.06,1.0),(4.0,6,11,.49,.45)]
    return {name:longitudinal([(y,s*x,z,rx,rz) for y,x,z,rx,rz in ypoints],size=44)
            for s,name in ((-1,"left_ridge"),(1,"right_ridge"))}

def loft_invoke(name,sections,interpolation="cubic",caps=True,samples=2):
    return f'''let {name} = capability.invoke("hypermedia.manifold.loft", {{
        sections: [{sections}],
        interpolation: "{interpolation}", samples: {samples}, caps: {str(caps).lower()}
    }});'''

def as_mesh(name,parts):
    return [assemble_vibe(name+"_composition",parts),
            f'let {name} = capability.invoke("hypermedia.manifold.realize_instances", {{instances: {{prototype: {name}_composition.mesh, points: [[0,0,0]]}}}});']

def sculpt_vibe():
    rows = [HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    shapes={"embryo":embryo(18),"foregut":foregut(),"brain":brain(),"coelom":coelom(),
            "optic_slit":optic_slit()}
    for name,rings in shapes.items():
        rows.append(loft_invoke(name,vibe_sections(rings)))
    for name in ("foregut","brain","coelom","optic_slit"):
        rows.append(loft_invoke(name+"_inward",vibe_sections(list(reversed(shapes[name])))))
    rows.extend(as_mesh("wall_mesh",("embryo","foregut_inward","brain_inward","coelom_inward","optic_slit_inward")))
    return rows

def probe():
    rows = sculpt_vibe()
    entries = {}
    for name in ("wall_mesh","embryo","foregut","brain","coelom","optic_slit"):
        rows.append(compile_mesh(name+"_leaf",name,name))
        entries[f"{name}.10d"] = name+"_leaf"
    export = run_native_source(GEOMETRY,file_bank(rows,entries))
    if not (GEOMETRY/"preview").exists():
        native(GEOMETRY,["preview","--asset",export/"wall_mesh.10d","--out",GEOMETRY/"preview"],GEOMETRY/"preview.log")
    print(export,flush=True)



def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def pin(path, expected=None):
    actual = sha(path)
    if expected and actual != expected:
        raise SystemExit(f"digest mismatch {path}\n expected {expected}\n actual   {actual}")
    return {"path": Path(path).as_posix(), "sha256": actual, "bytes": Path(path).stat().st_size}


def write_text(path, text, overwrite=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        prior = path.read_text(encoding="utf-8")
        if prior != text and not overwrite:
            raise SystemExit(f"refusing to overwrite differing {path}")
        if prior == text:
            return pin(path)
    path.write_text(text, encoding="utf-8", newline="\n")
    return pin(path)


def write_json(path, doc, overwrite=False):
    return write_text(path, json.dumps(doc, indent=2, ensure_ascii=False) + "\n", overwrite=overwrite)


def fmt(value):
    text = f"{value:.9f}".rstrip("0").rstrip(".")
    if text == "-0":
        return "0"
    return text


def vibe_sections(rings):
    rows = []
    for ring_pts in rings:
        body = ",".join("[" + ",".join(fmt(axis) for axis in point) + "]" for point in ring_pts)
        rows.append("[" + body + "]")
    return ",\n".join(rows)


def difference_invoke(name, a, b):
    return f"""let {name} = capability.invoke("hypermedia.manifold.boolean_3d", {{
    a: {a}, b: {b}, op: "difference"
}});"""


def identity_from_10d(path):
    data = Path(path).read_bytes()
    if data[:6] != b"10d\0\2\0":
        raise SystemExit(f"not a v2 10d: {path}")
    table, count = unpack_from("<II", data, 56)
    sections = {}
    for j in range(count):
        row = table + 24 * j
        kind = data[row]
        offset, size = unpack_from("<II", data, row + 4)
        sections[kind] = data[offset : offset + size]
    mid = sections.get(15, b"")
    fields = {}
    for j in range(112, len(mid), 48):
        kind = unpack_from("<H", mid, j + 8)[0]
        section = unpack_from("<I", mid, j + 20)[0]
        offset, size = unpack_from("<QQ", mid, j + 28)
        fields.setdefault(kind, []).append(sections.get(section, b"")[offset : offset + size])
    holo = fields.get(0x306, [b""])[0]
    sdfb = fields.get(0x307, [b""])[0]
    cbld = fields.get(0x305, [b""])[0]
    mesh = sections.get(1, b"")
    mesh_vertices = unpack_from("<I", mesh, 4)[0] if len(mesh) >= 12 else 0
    mesh_triangles = unpack_from("<I", mesh, 8)[0] if len(mesh) >= 12 else 0
    blob = data
    return {
        "sha256": sha256(data).hexdigest(),
        "archetype_entity_id": mid[16:32].hex() if len(mid) >= 32 else None,
        "bytes": len(data),
        "typed": {f"0x{kind:03x}": len(payloads) for kind, payloads in sorted(fields.items())},
        "section_types": {f"0x{kind:02x}": len(payload) for kind, payload in sorted(sections.items())},
        "has_sdfb": 0x307 in fields or 24 in sections,
        "has_holo": 0x306 in fields and holo[:4] == b"HOLO",
        "has_cbld": 0x305 in fields,
        "has_aref": 0x301 in fields,
        "has_iovr": 0x302 in fields,
        "has_inst": 0x303 in fields,
        "has_skl2": 0x10 in sections,
        "holo_magic": holo[:4].decode("ascii", errors="replace") if holo else None,
        "sdfb_magic": sdfb[:4].decode("ascii", errors="replace") if sdfb else (
            sections.get(24, b"")[:4].decode("ascii", errors="replace") if 24 in sections else None
        ),
        "cbld_magic": cbld[:4].decode("ascii", errors="replace") if cbld else None,
        "inline_mesh": 1 in sections,
        "mesh_vertex_count": mesh_vertices,
        "mesh_triangle_count": mesh_triangles,
        "string_table_intestinal_lumen": blob.find(b"#intestinal-lumen") >= 0,
        "string_table_enteric_neural_canal": blob.find(b"#enteric-neural-canal") >= 0,
        "string_table_enteric_wall": blob.find(b"#enteric-wall") >= 0,
    }


def gpu_busy(text):
    lowered = (text or "").lower()
    return any(
        token in lowered
        for token in (
            "gpu busy",
            "gpu is busy",
            "device busy",
            "resource busy",
            "slot busy",
            "in use by another",
            "vk_error_device_lost",
            "vk_not_ready",
            "failed to create device",
            "queue is busy",
        )
    )


def native(cwd, args, log=None, timeout=3600, check=True, gpu=False):
    heartbeat()
    if sha(SYNTH) != SYNTH_SHA:
        raise SystemExit("synth.exe digest is not 0.0.41.21")
    env = os.environ.copy()
    env["SYNTH_INPUT_ROOT"] = r"C:\github"
    env["SYNTH_OUTPUT_ROOT"] = r"C:\github\synth"
    command = [str(SYNTH), *map(str, args)]
    delays = (0, 120, 180) if gpu else (0,)
    last = None
    for attempt, delay in enumerate(delays):
        heartbeat()
        if delay:
            sleep(delay)
        if log is None:
            result = subprocess.run(
                command, cwd=cwd, env=env, timeout=timeout, capture_output=True, encoding="utf-8"
            )
            text = (result.stdout or "") + "\n" + (result.stderr or "")
        else:
            log.parent.mkdir(parents=True, exist_ok=True)
            mode = "wb" if attempt == 0 else "ab"
            with log.open(mode) as handle:
                if attempt:
                    handle.write(f"\n--- GPU retry after {delay}s ---\n".encode("utf-8"))
                result = subprocess.run(
                    command, cwd=cwd, env=env, timeout=timeout, stdout=handle, stderr=subprocess.STDOUT
                )
            text = log.read_text(encoding="utf-8", errors="replace") if result.returncode else ""
        last = result
        if result.returncode == 0:
            return result
        if not gpu or not gpu_busy(text) or attempt == len(delays) - 1:
            if check:
                raise subprocess.CalledProcessError(result.returncode, command, output=text)
            return result
    return last


def assemble_vibe(name, keys):
    parts = ",".join(f'{{key: "{key}", mesh: {key}}}' for key in keys)
    return f'let {name} = capability.invoke("hypermedia.manifold.sweep_assembly_profile", {{title: "{name}", parts: [{parts}]}});'


def compile_mesh(variable, mesh, entity):
    return f'let {variable} = capability.invoke("hypermedia.manifold.compile_10d", {{mesh: {mesh}, entity_iri: "{ASSET_IRI}#{entity}"}});'


def file_bank(rows, entries):
    return "\n".join(rows) + "\nlet mut asset = {files: [\n" + ",\n".join(
        f'{{key: "{key}", resource: {handle}}}' for key,handle in entries.items()
    ) + "\n]};\n"


def run_native_source(folder,vibe):
    write_text(folder/"source.vibe",vibe)
    preflight((folder/"source.vibe").read_text(encoding="utf-8"))
    hmc = folder/"source-leaf.hmc"
    if not hmc.exists():
        native(folder,["produce","--profile","files","--quality-profile","production16",
            "--source",folder/"source.vibe","--out",hmc,"--export-dir",folder/"export"],
            folder/"produce.log")
    return folder/"export"


def sparql_read(folder,vault,query):
    native_result = native(folder,["sparql","--vault",vault,"--query",query,"--format","json","--limit",1000])
    result = json.loads(native_result.stdout)
    return result.get("bindings",[])


def mesh_sections(path):
    """Read canonical quantized vertices and the native index buffer."""
    data = path.read_bytes()
    table, count = unpack_from("<II",data,56)
    start, length = next(
        unpack_from("<II", data, table+24*i+4) for i in range(count)
        if data[table+24*i] == 1
    )
    mesh = data[start:start+length]
    flags, verts, tris = unpack_from("<H2xII",mesh,0)
    positions = [unpack_from("<3H",mesh,40+6*i) for i in range(verts)]
    face_format = "<3H" if flags & 1 else "<3I"
    width = 6 if flags & 1 else 12
    faces = [unpack_from(face_format,mesh,40+6*verts+width*j) for j in range(tris)]
    mins = unpack_from("<3f",mesh,12)
    maxs = unpack_from("<3f",mesh,24)
    return positions, faces, mins, maxs


def cut_contours(surface, plane, include_tissue=False):
    """Measure closed cavity contours in the native triangle surface."""
    pivot = max(range(3), key=lambda axis: abs(plane[axis]))
    axes = [axis for axis in range(3) if axis != pivot]
    graph = defaultdict(set)
    for triangle in surface:
        values = [sum(p[i]*plane[i] for i in range(3)) + plane[3] for p in triangle]
        hits = set()
        for i in range(3):
            j = (i + 1) % 3
            if (values[i] < 0) == (values[j] < 0):
                continue
            t = values[i] / (values[i] - values[j])
            hits.add(tuple(round((triangle[i][axis] + t*(triangle[j][axis] - triangle[i][axis])) * 1e8)
                           for axis in axes))
        if len(hits) == 2:
            first, second = hits
            graph[first].add(second)
            graph[second].add(first)
    remaining = set(graph)
    loops = []
    open_vertices = sum(len(neighbors) != 2 for neighbors in graph.values())
    while remaining:
        first = min(remaining)
        stack, component = [first], {first}
        while stack:
            point = stack.pop()
            unseen = graph[point] - component
            component.update(unseen)
            stack.extend(unseen)
        remaining.difference_update(component)
        if len(component) < 3 or any(len(graph[point]) != 2 for point in component):
            continue
        points, visited = [first], {first}
        previous, point = first, min(graph[first])
        while point not in visited:
            points.append(point)
            visited.add(point)
            following, = graph[point] - {previous}
            previous, point = point, following
        if point != first or visited != component:
            raise ValueError("Closed mesh section failed to trace a simple polygon")
        pairs = list(zip(points, points[1:] + points[:1]))
        moments = [(a[0]*b[1]-a[1]*b[0], a, b) for a, b in pairs]
        twice_area = sum(c for c, _, _ in moments)
        if abs(twice_area) < 1:
            continue
        xyz = [0.0, 0.0, 0.0]
        for k, axis in enumerate(axes):
            xyz[axis] = sum(c*(a[k]+b[k]) for c, a, b in moments) * 1e-8 / (3*twice_area)
        xyz[pivot] = -(plane[3] + sum(plane[axis]*xyz[axis] for axis in axes)) / plane[pivot]
        area = abs(twice_area) * 0.5 * 1e-10 / abs(plane[pivot])
        loops.append((points, {"centroidM": xyz, "areaMm2": area}))

    def contains(polygon, point):
        x, y = point
        inside = False
        for p, q in zip(polygon, polygon[1:] + polygon[:1]):
            if (p[1] > y) != (q[1] > y):
                inside ^= x < p[0] + (q[0] - p[0]) * (y - p[1]) / (q[1] - p[1])
        return inside

    depths = [sum(contains(outer,polygon[0]) for outer,other in loops
                  if other["areaMm2"]>meta["areaMm2"]) for polygon,meta in loops]
    cavities = []
    for (polygon,meta),depth in zip(loops,depths):
        if depth % 2:
            islands = [other["areaMm2"] for (inside,other),inner_depth in zip(loops,depths)
                       if inner_depth==depth+1 and contains(polygon,inside[0])]
            cavities.append({**meta,"excludedTissueIslandsMm2":islands,
                              "netLumenAreaMm2":meta["areaMm2"]-sum(islands)})
    summary = {"openVertices":open_vertices,"wallAndCavityContourCount":len(loops),"cavities":cavities}
    if include_tissue:
        summary["contoursWithNesting"] = [{"depth":depth,**meta} for (_,meta),depth in zip(loops,depths)]
        summary["netTissueAreaMm2"] = sum((-1)**depth*meta["areaMm2"] for (_,meta),depth in zip(loops,depths))
    return summary


def mesh_surface(path):
    quantized,faces,lo,hi = mesh_sections(path)
    points = [tuple(a+(b-a)*q/65535 for q,a,b in zip(p,lo,hi)) for p in quantized]
    return [tuple(points[i] for i in tri) for tri in faces]


def topology_probe(path):
    vertices,faces,lo,hi = mesh_sections(path)
    counts = Counter()
    signs = Counter()
    adjacent = defaultdict(set)
    degenerate = 0
    for f in faces:
        triangle = [vertices[i] for i in f]
        if len(set(triangle))<3:
            degenerate += 1
            continue
        for a,b in zip(triangle,triangle[1:]+triangle[:1]):
            edge = tuple(sorted((a,b)))
            counts[edge] += 1
            signs[edge] += 1 if a<b else -1
            adjacent[a].add(b)
            adjacent[b].add(a)
    unseen = set(adjacent)
    components = []
    lookup = {}
    while unseen:
        root = unseen.pop()
        stack = [root]
        component = [root]
        index = len(components)
        lookup[root] = index
        while stack:
            point=stack.pop()
            fresh = adjacent[point]&unseen
            stack.extend(fresh)
            component.extend(fresh)
            lookup.update((p,index) for p in fresh)
            unseen.difference_update(fresh)
        bounds = [[lo[a]+(hi[a]-lo[a])*func(q[a] for q in component)/65535 for a in range(3)]
                  for func in (min,max)]
        components.append({"vertices":len(component),"boundsM":bounds,"signedVolumeMm3":0.0,
                           "openEdges":0,"nonmanifoldEdges":0,"windingDefects":0})
    for (a,b),count in counts.items():
        comp = components[lookup[a]]
        comp["openEdges"] += count==1
        comp["nonmanifoldEdges"] += count>2
        comp["windingDefects"] += signs[(a,b)]!=0
    for a,b,c in mesh_surface(path):
        q = tuple(round((v-u)*65535/(w-u)) for v,u,w in zip(a,lo,hi))
        cross = (b[1]*c[2]-b[2]*c[1], b[2]*c[0]-b[0]*c[2], b[0]*c[1]-b[1]*c[0])
        components[lookup[q]]["signedVolumeMm3"] += 1e9*sum(x*y for x,y in zip(a,cross))/6
    negative = sum(c["signedVolumeMm3"]<0 for c in components)
    strict = len(components)==9 and negative==3 and degenerate==0 and all(
        not(c["openEdges"] or c["nonmanifoldEdges"] or c["windingDefects"]) for c in components)
    return {"triangles":len(faces),"degenerateTriangles":degenerate,"components":components,
            "negativeComponents":negative,"pass":strict}


def section_bytes(path, want):
    data = path.read_bytes()
    table,count = unpack_from("<II",data,56)
    for i in range(count):
        row = table+24*i
        if data[row]==want:
            pos,size=unpack_from("<II",data,row+4)
            return data[pos:pos+size]
    raise ValueError(f"Missing 10D section {want}")


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def subtract(a,b):
    return tuple(v-w for v,w in zip(a,b))


def dot(a,b):
    return sum(v*w for v,w in zip(a,b))


def intersects_segment_triangle(a,b,u,v,w):
    edge = subtract(b,a)
    side1,side2 = subtract(v,u),subtract(w,u)
    x = cross(edge,side2)
    det = dot(side1,x)
    if abs(det)<1e-15:
        return False
    q = subtract(a,u)
    s = dot(q,x)/det
    if not 1e-8<s<1-1e-8:
        return False
    r = cross(q,side1)
    t = dot(edge,r)/det
    if t<=1e-8 or s+t>=1-1e-8:
        return False
    return 1e-8<dot(side2,r)/det<1-1e-8


def proper_intersections(path):
    """Screen strict nonadjacent edge/face crossings on quantized native geometry."""
    raw,faces,lo,hi = mesh_sections(path)
    vertices = [tuple(a+(b-a)*q/65535 for q,a,b in zip(v,lo,hi)) for v in raw]
    triangles = [tuple(vertices[index] for index in face) for face in faces]
    bounds = [(tuple(min(v[i] for v in t) for i in range(3)),tuple(max(v[i] for v in t) for i in range(3)))
              for t in triangles]
    bins = defaultdict(list)
    found = []
    for i,(lo,hi) in enumerate(bounds):
        cells = list(product(*(range(int(a//.002),int(b//.002)+1) for a,b in zip(lo,hi))))
        earlier = set(j for cell in cells for j in bins[cell])
        for cell in cells:
            bins[cell].append(i)
        current = triangles[i]
        for j in earlier:
            other_lo,other_hi = bounds[j]
            if any(a>d or b<c for a,b,c,d in zip(lo,hi,other_lo,other_hi)):
                continue
            if set(faces[i]) & set(faces[j]):
                continue
            other = triangles[j]
            if any(intersects_segment_triangle(a,b,*target)
                   for source,target in ((current,other),(other,current))
                   for a,b in zip(source,source[1:]+source[:1])):
                found.append((i,j))
                if len(found)>=25:
                    return {"properCrossings":found,"stoppedAt25":True}
    return {"properCrossings":found,"stoppedAt25":False}


def read_field(field):
    raw = field.read_bytes()
    version, encoding, count = unpack_from("<HBxI",raw,4)
    assert raw[:4]==b"SDFB" and version in (2,3) and encoding==1
    origin = unpack_from("<3f",raw,12)
    spacing = unpack_from("<3f",raw,24)
    scale = unpack_from("<f",raw,36)[0]
    dims = tuple(8*n for n in unpack_from("<3I",raw,40))
    stride = (len(raw)-64)//count
    levels = defaultdict(dict)
    for i in range(count):
        start = 64+i*stride
        x,y,z,level = unpack_from("<IIIB",raw,start)
        for j,value in enumerate(unpack_from("<512h",raw,start+64)):
            levels[level][(x*8+j%8,y*8+j//8%8,z*8+j//64)] = value*scale
    top = max(levels)
    factor = 2**top
    dim = tuple((n-1)*factor+1 for n in dims)
    step = tuple(v/factor for v in spacing)
    def distance(cell,level=top):
        if level==0:
            return levels[0].get(cell,32767*scale)
        exact = levels[level].get(cell)
        if exact is not None:
            return exact
        weights = [[(v//2,1)] if v%2==0 else [(v//2,.5),(v//2+1,.5)] for v in cell]
        return sum(wx*wy*wz*distance((x,y,z),level-1) for (x,wx),(y,wy),(z,wz) in product(*weights))
    return origin,step,dim,top,distance


def tetra_sample(p,origin,step,dist):
    local = [(value-a)/s for value,a,s in zip(p,origin,step)]
    base = [int(f//1) for f in local]
    frac = [f-i for f,i in zip(local,base)]
    order = sorted(range(3), key=lambda i:frac[i],reverse=True)
    weights = [1-frac[order[0]],frac[order[0]]-frac[order[1]],frac[order[1]]-frac[order[2]],frac[order[2]]]
    result = weights[0]*dist(tuple(base))
    for i,w in zip(order,weights[1:]):
        base[i] += 1
        result += w*dist(tuple(base))
    return result


def read_cbor(stream):
    # QBDL v1 writes a definite-length CBOR footer.
    def take(count):
        data = stream.read(count)
        if len(data) != count:
            raise ValueError("Truncated CBOR footer")
        return data

    header = take(1)[0]
    kind, extra = divmod(header, 32)
    if extra >= 28:
        raise ValueError("Unsupported CBOR header")
    value = extra if extra < 24 else int.from_bytes(take(1 << (extra - 24)), "big")
    if kind == 0:
        return value
    if kind == 1:
        return -1 - value
    if kind == 2:
        return take(value)
    if kind == 3:
        return take(value).decode("utf-8")
    if kind == 4:
        return [read_cbor(stream) for _ in range(value)]
    if kind == 5:
        return {read_cbor(stream): read_cbor(stream) for _ in range(value)}
    if kind == 7 and extra in (20, 21, 22):
        return {20: False, 21: True, 22: None}[extra]
    raise ValueError("Unsupported CBOR type in package index")


def verify_hmc_members(bundle, export, names):
    """Verify native bundle contents against their indexed and exported bytes."""
    verified = {}
    with bundle.open("rb") as stream:
        header = stream.read(64)
        version, flags, count, start, size, total = unpack_from("<HHIQQQ", header, 4)
        if header[:4] != b"QBDL" or version != 1 or total != bundle.stat().st_size or start+size != total:
            raise RuntimeError(f"Invalid QBDL bundle structure: {bundle}")
        stream.seek(start)
        index = BytesIO(stream.read(size))
        rows = read_cbor(index)
        entries = {row["key"]:row for row in rows}
        if count != len(entries) or index.tell() != size:
            raise RuntimeError(f"Invalid QBDL member index: {bundle}")
        for name in names:
            key = "outputs/" + name
            row = entries[key]
            offset,length = row["offset"],row["length"]
            if offset < 64 or offset%(4096 if flags & 1 else 64) or offset+length > start:
                raise RuntimeError(f"Invalid QBDL member extent: {key}")
            stream.seek(offset)
            data = stream.read(length)
            digest = sha256(data).hexdigest()
            if digest != bytes(row["sha256"]).hex() or digest != sha(export/name):
                raise RuntimeError(f"QBDL member digest mismatch: {key}")
            verified[key] = digest
    return verified


def preflight(vibe):
    forbid = r'seal_leaf_assembly_10d|compile_vertebrate_anatomy_10d|import_mesh|fovea_cutter|op\s*:\s*"union"|scale\s*:\s*\[\s*-1'
    if re.search(forbid,vibe) or re.search(r'anatomy-wave67-[^/"]*\.q42',vibe):
        raise ValueError("Generated Vibe failed native operation and locality preflight")


def cut_vibe(output,mesh,origin,normal):
    return f'''let {output} = capability.invoke("hypermedia.manifold.bisect_plane",
       {{mesh: {mesh}, plane_origin: {list(origin)}, plane_normal: {list(normal)}, fill_cap: false}});'''


def decoded_points(path):
    quantized,faces,low,high = mesh_sections(path)
    points = [tuple(a+(b-a)*q/65535 for q,a,b in zip(vertex,low,high)) for vertex in quantized]
    bounds = tuple((b-a)/65535 for a,b in zip(low,high))
    return points,faces,bounds


def no_edge_faults(topology):
    return not topology["degenerateTriangles"] and all(
        row["openEdges"]==row["nonmanifoldEdges"]==row["windingDefects"]==0 for row in topology["components"])

if __name__=="__main__" and "probe" in sys.argv:
    probe()

def geometry_gate():
    source=GEOMETRY/"export/wall_mesh.10d"
    topo=topology_probe(source)
    assert len(topo["components"])==5 and topo["negativeComponents"]==4 and no_edge_faults(topo),topo
    screen=proper_intersections(source)
    assert not screen["properCrossings"],screen
    native=mesh_surface(source)
    optic = mesh_surface(GEOMETRY/"export/optic_slit.10d")
    cuts={key:cut_contours(native,plane,include_tissue=True) for key,plane,index,_ in PLANES if index!=2}
    key,plane,_,_=PLANES[2]
    optic_shape=cut_contours(optic,plane,include_tissue=True)
    assert len(optic_shape["contoursWithNesting"])==1 and optic_shape["openVertices"]==0,optic_shape
    cuts[key] = {**optic_shape,"cavities":optic_shape["contoursWithNesting"],"sourceScope":"registered standalone positive cast"}
    assert all(c["openVertices"]==0 and len(c["cavities"])==1 for c in cuts.values()),cuts
    for key,_,index,_ in PLANES:
        center=cuts[key]["cavities"][0]["centroidM"]
        target=TARGETS[index]
        assert sqrt(sum((p-q)**2 for p,q in zip(center,target))) < (.013 if index==1 else .0065),(key,center,target)
    exact={key:cut_contours(native,plane,include_tissue=True) for key,plane in EXACT.items()}
    write_json(GEOMETRY/"geometry-gate.json",{**RIGHTS_JSON,"pass":True,"source":pin(source),
        "components":topo["components"],"crossings":screen,"sourceContours":cuts,"exactControlContours":exact})
    return cuts

def rig_vibe():
    roles=("cs18-embryo","pharyngeal-apparatus","forebrain-midbrain","optic-cup","mesonephric-trunk",
           "otic-vesicle","lens-vesicle","left-hand-plate","right-hand-plate","left-foot-plate","right-foot-plate",
           "left-mesonephric-ridge","right-mesonephric-ridge",*FRAGMENTS)
    parents=(None,0,0,0,0,0,3,0,0,0,0,4,4,1,2,3,4)
    joints=[]
    for role,parent in zip(roles,parents):
        relationship=f"parent: {parent}," if parent is not None else ""
        joints.append(f'''{{iri: "{ASSET_IRI}#{role}", {relationship} swing_twist_rad: [0,0,0,0],
          solver_regime: 0, cortical_bmd_mg_cm3: 0, trabecular_bv_tv: 0, bone_length_m: 0,
          segment_mass_kg: 0, epistemic_tier: 6, observation_method: 0, confidence_q8: 150,
          flags: 0, provenance_assertion_idx: 0}}''')
    return 'let rigged = capability.invoke("hypermedia.kinetics.compile_skl2_rig", {source: sealed.asset, joints: ['+ ",".join(joints) + ']});'

def optic_local_vibe():
    rows = [HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    rows.append(loft_invoke("cup",vibe_sections(sensory_tissue()["optic_cup"])))
    rows.append(loft_invoke("slit_inward",vibe_sections(list(reversed(optic_slit())))))
    rows.extend(as_mesh("optic_local",("cup","slit_inward")))
    return rows

def field_folder(index):
    return ("field-0","field-1-head","field-2","field-3-trunk-tight")[index]


def regional_source(index):
    rows=[HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    samples=embryo(18)
    if index==1:
        walls=[row for row in samples if row[0][1]>=.02899]
        cavity=brain()
    else:
        walls=[row for row in samples if -.01301<=row[0][1]<=.01101]
        cavity=[row for row in coelom() if -.00951<=row[0][1]<=.00301]
    rows.append(loft_invoke("outer_wall",vibe_sections(walls)))
    rows.append(loft_invoke("inward_cavity",vibe_sections(list(reversed(cavity)))))
    rows.extend(as_mesh("region_mesh",("outer_wall","inward_cavity")))
    return rows


def seal_pass(index, refine=True):
    if index==2:
        rows=optic_local_vibe()
        source="optic_local"
    elif index in (1,3):
        rows=regional_source(index)
        source="region_mesh"
    else:
        rows=sculpt_vibe()
        source="wall_mesh"
    stem=FRAGMENTS[index]
    refine_args = {
        0:", refinement_bounds: [[-0.009,0.012,0.010],[0.009,0.028,0.023]]",
        3:", refinement_bounds: [[-0.004,-0.010,0.015],[0.004,-0.005,0.020]]",
    }
    refinement = refine_args.get(index,"") if refine else ""
    walls=(WALL,ASSET_IRI+"#registered-cranial-wall",ASSET_IRI+"#bilaminar-optic-cup-wall",
           ASSET_IRI+"#registered-mesonephric-trunk-wall")
    rows.append(f'''let sealed = capability.invoke("hypermedia.manifold.seal_sdf_brick_10d", {{
        mesh: {source}, entity_iri: "{ASSET_IRI}", wall_iri: "{walls[index]}",
        lumen_iri: "{CAVITIES[index]}", resolution: {56 if index==0 else 48}, padding: 0.003,
        narrow_band_voxels: 4.0{refinement}
    }});''')
    entries={f"{stem}.10d":"sealed.asset",f"{stem}.sdfb":"sealed.field"}
    for num,(key,plane,owner,label) in enumerate(PLANES):
        if owner==index:
            rows.append(f'''let cut_{num} = capability.invoke("hypermedia.manifold.configure_interactive_cutaway", {{
                source: sealed.asset, plane_abcd: [{",".join(map(fmt,plane))}]
            }});''')
            entries[f"sections/{key}.json"]=f"cut_{num}.descriptor"
    if index==0:
        rows.append(rig_vibe())
        entries.update({f"{SLUG}.10d":"rigged.container_10d",f"{SLUG}.sdfb":"sealed.field"})
    stem_dir=field_folder(index) if refine else f"field-{index}-cold"
    return run_native_source(RUN/stem_dir,file_bank(rows,entries))

def stage_lens(stage):
    if stage==14:
        # Early ectoderm rolls across a genuine lip and forms a blind open pit.
        profiles=longitudinal([(-3.8,0,0,.5,.5),(-3.25,0,0,1.8,1.7),(-2.2,0,0,2.6,2.35),
            (-.8,0,0,2.95,2.62),(.5,0,0,2.7,2.48),(.85,0,0,2.45,2.18),(1,0,0,2.08,1.9),
            (.84,0,0,1.72,1.54),(.5,0,0,1.63,1.46),(-.45,0,0,1.30,1.27),
            (-1.2,0,0,.98,.98),(-1.8,0,0,.60,.59),(-2.05,0,0,.25,.26)],size=56)
        return {"lens_pit_cs14":rotate_eye(profiles,cx=21.1)}
    if stage==15:
        lens_outer=sensory_tissue()["lens"]
        inner=longitudinal([(-2.55,0,0,.55,.55),(-2.15,0,0,1.1,1.08),(-1.3,0,0,1.58,1.5),
            (-.35,0,0,1.59,1.51),(.35,0,0,1.18,1.09),(.85,0,0,.48,.43)],size=48)
        return {"lens_vesicle_outer_cs15":lens_outer,"lens_vesicle_inward_cs15":list(reversed(rotate_eye(inner,cx=21.1)))}
    return {"lens_fiber_stage18":sensory_tissue()["lens"]}

def dissection():
    rows=sculpt_vibe()
    entries={}
    for stage in range(14,19):
        var=f"stage{stage}"
        rows.append(loft_invoke(var,vibe_sections(embryo(stage))))
        rows.append(compile_mesh(var+"_leaf",var,f"carnegie-stage-{stage}"))
        entries[f"stages/cs{stage}.10d"]=var+"_leaf"
    shapes={**sensory_tissue(),**ridges()}
    for stage in (14,15,18):
        shapes.update(stage_lens(stage))
    for name,rings in shapes.items():
        rows.append(loft_invoke(name,vibe_sections(rings)))
    rows.extend(as_mesh("lens_vesicle_cs15",("lens_vesicle_outer_cs15","lens_vesicle_inward_cs15")))
    rows.extend(as_mesh("optic_anatomy",("optic_cup","optic_slit_inward")))
    rows.extend(as_mesh("urogenital_ridges",("right_ridge","left_ridge")))
    rows.append(cut_vibe("exact_midline","wall_mesh",(0,0,0),(1,0,0)))
    rows.append(cut_vibe("optic_half","optic_anatomy",(0,0,.0166),(0,0,1)))
    rows.append(cut_vibe("optic_control","wall_mesh",(0,0,.018),(0,0,1)))
    rows.append(cut_vibe("lens_half","lens_vesicle_cs15",(0,0,.0166),(0,0,1)))
    rows.extend(as_mesh("sensory_context",("optic_anatomy","lens","otic")))
    for key,name in (
        ("controls/midsagittal-pharyngeal-foregut.10d","exact_midline"),
        ("controls/coronal-optic-otic-vesicles.10d","optic_control"),
        ("details/registered-optic-lens-and-otic-context.10d","sensory_context"),
        ("details/paired-mesonephric-ridges.10d","urogenital_ridges"),
        ("details/cs14-open-lens-pit.10d","lens_pit_cs14"),
        ("details/cs15-closed-lens-vesicle.10d","lens_vesicle_cs15"),
        ("details/cs15-lens-vesicle-dissection.10d","lens_half"),
        ("details/cs18-lens-fiber-stage.10d","lens_fiber_stage18"),
        ("details/optic-cup.10d","optic_anatomy"),("details/optic-cup-sectional.10d","optic_half"),("details/otic-vesicle.10d","otic"),
        ("details/foregut-and-pouches.10d","foregut"),("details/brain-vesicle-space.10d","brain"),
    ):
        rows.append(compile_mesh(name+"_leaf",name,Path(key).stem))
        entries[key]=name+"_leaf"
    export=run_native_source(RUN/"details",file_bank(rows,entries))
    for key in [*(f"stages/cs{stage}.10d" for stage in range(14,19)),
            "controls/midsagittal-pharyngeal-foregut.10d","details/registered-optic-lens-and-otic-context.10d",
            "details/paired-mesonephric-ridges.10d","details/foregut-and-pouches.10d"]:
        target=export.parent/(Path(key).stem+"-preview")
        if not target.exists():
            native(export.parent,["preview","--asset",export/key,"--out",target],export.parent/(Path(key).stem+"-preview.log"))
    print(export,flush=True)

if __name__=="__main__" and "seals" in sys.argv:
    geometry_gate()
    with ThreadPoolExecutor(max_workers=3) as pool:
        print(list(pool.map(seal_pass,range(4))),flush=True)

if __name__=="__main__" and "details" in sys.argv:
    dissection()

FMA=Path("C:/github/ontology/biomedical/FMA/fma.q42")
UBERON=Path("C:/github/ontology/biomedical/uberon/uberon.q42")
FMA_NS="http://purl.org/sig/ont/fma/fma"
OBO="http://purl.obolibrary.org/obo/"
ONTOLOGY = (
    (FMA,"296970","Embryo"),(FMA,"293015","Pharyngeal arch"),(FMA,"293063","Pharyngeal pouch"),
    (FMA,"323176","Optic cup"),(FMA,"302920","Otic vesicle"),(FMA,"72171","Mesonephros"),
    (FMA,"296794","Hand plate"),(UBERON,"UBERON_0000922","embryo"),
    (UBERON,"UBERON_0001041","foregut"),(UBERON,"UBERON_0002539","pharyngeal arch"),
    (UBERON,"UBERON_0003072","optic cup"),(UBERON,"UBERON_0005426","lens vesicle"),
    (UBERON,"UBERON_0003887","intraembryonic coelom"),(UBERON,"UBERON_0000080","mesonephros"),
)
SOURCES = (
    ("https://pubmed.ncbi.nlm.nih.gov/27884980/","de Bakker and colleagues, 3D annotated Carnegie Collection specimens"),
    ("https://medicalmuseum.health.mil/assets/documents/collections/hdac/stage15.pdf","O’Rahilly and Müller Carnegie stage 15 series with closed lens vesicle and hand plate"),
    ("https://onlinelibrary.wiley.com/doi/10.1111/joa.13514","Histological atlas study of Carnegie external surface development"),
    ("https://maternofetal.net/wp-content/uploads/PDF/Human%20development%20Carnegie%20stages.pdf","Harkness and Baird, reviewed human embryo stage morphology and variation"),
)
STAGE_ROWS = {
    14:((5,7),"Four limb buds and distinct early mandibular-hyoid pharyngeal region. Open lens pit, invaginating optic cup and otic vesicle."),
    15:((7,9),"Upper limb broadens into a hand plate. Lens vesicle has separated from the surface ectoderm. Caudal limb remains an early bud."),
    16:((8,11),"Paddled hand plate begins radial digital organization. Foot plate is distinguishable, with paired limbs still attached by broad bases."),
    17:((11,14),"Hand digital ridges become more evident and do not separate into mature fingers. The developing foot retains a distal plate."),
    18:((13,17),"Early toe rays and shallow hand interdigital notches, with cervical flattening and less conspicuous caudal pharyngeal surface arches."),
}
OPEN_SCOPE = (
    "Five original, staged external teaching envelopes preserve Carnegie ordering. The CS18 internal model is a representative finite organogenesis sample derived from reference stage anatomy.",
    "Crown–rump reference intervals describe historical stage populations. Display geometry has a teaching scale with enlarged small compartments and no linkage to a donor.",
    "Pharyngeal external arches are strongest early and regress from the cervical surface as development proceeds. Pouch regions in the CS18 field represent a sampled pharyngeal foregut with finite cranial and caudal limits.",
    "The intraretinal space lies between opposing optic cup layers. The lens compartment and otic vesicle have separately addressable morphology and their contents are outside that pick.",
    "The accompanying lens sequence represents an open early pit, a closed early vesicle, and a later fiber-filled lens form. Fine retinal differentiation, a continuous developmental solver, and vascular perfusion are outside the model.",
    "The mesonephric ridges are paired dorsal tissue. The fourth named region is the surrounding intraembryonic truncal coelomic compartment, with finite sampled boundaries and no inferred downstream connections.",
)
PREFIX = HEADER+f"""@prefix a: <{NS}> .
@prefix l: <{ASSET_IRI}#> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
@prefix fma: <http://purl.org/sig/ont/fma/> .
@prefix obo: <{OBO}> .
@prefix xsd: <http://www.w3.org/2001/XMLSchema#> .
"""

def confirm_identity():
    assert sha(SYNTH)==SYNTH_SHA
    def check(entry):
        vault,key,label=entry
        iri=(FMA_NS if vault==FMA else OBO)+key
        query=f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}"
        rows=sparql_read(HERE,vault,query)
        actual=[str(row["?label"]).removesuffix("@en").strip('"') for row in rows]
        assert label in actual,(iri,label,actual)
        return {"vault":str(vault),"iri":iri,"label":label,"readback":actual}
    with ThreadPoolExecutor(max_workers=2) as pool:
        facts=list(pool.map(check,ONTOLOGY))
    return {"vaults":[pin(FMA),pin(UBERON)],"readback":facts}

def overlay_n3():
    urls=", ".join(f"<{url}>" for url,_ in SOURCES)
    text=PREFIX+f"""
<{ASSET_IRI}> a a:HumanAnatomy ;
  rdfs:label "Carnegie stages 14–18 organogenesis atlas" ;
  a:hasStage l:cs14, l:cs15, l:cs16, l:cs17, l:cs18 ;
  a:primaryStage l:cs18 ;
  skos:closeMatch fma:fma296970, obo:UBERON_0000922 ;
  dct:source {urls} ; dct:rights "{RIGHTS}" ; dct:license <{LICENSE_IRI}> .
l:pharyngeal-apparatus a:hasPart l:arch-1, l:arch-2, l:arch-3, l:arch-4 ;
  a:hasCompartment l:{FRAGMENTS[0]} .
l:arch-1 a a:PharyngealArch ; skos:closeMatch fma:fma293015, obo:UBERON_0002539 .
l:arch-2 a a:PharyngealArch ; skos:closeMatch fma:fma293015 .
l:arch-3 a a:PharyngealArch ; skos:closeMatch fma:fma293015 .
l:arch-4 a a:PharyngealArch ; skos:closeMatch fma:fma293015 .
l:{FRAGMENTS[0]} a a:Compartment ; skos:closeMatch obo:UBERON_0001041 ;
  a:contacts l:pharyngeal-apparatus ; a:contentType l:PharyngealForegutLuminalFluid .
l:forebrain-midbrain a:hasCompartment l:{FRAGMENTS[1]} .
l:{FRAGMENTS[1]} a a:Compartment ; a:contentType l:VesicularNeuroepithelialFluid ;
  a:contacts l:forebrain-midbrain .
l:optic-cup skos:closeMatch fma:fma323176, obo:UBERON_0003072 ;
  a:hasPart l:inner-optic-layer, l:outer-optic-layer ;
  a:hasCompartment l:{FRAGMENTS[2]} .
l:inner-optic-layer a:boundsCompartment l:{FRAGMENTS[2]} .
l:outer-optic-layer a:boundsCompartment l:{FRAGMENTS[2]} .
l:{FRAGMENTS[2]} a a:Compartment ;
  a:contentType l:TransientIntraretinalFluidSpace ; a:contacts l:optic-cup .
l:otic-vesicle skos:closeMatch fma:fma302920 ; a:separateSensoryTissue l:optic-cup .
l:lens-vesicle skos:closeMatch obo:UBERON_0005426 ; a:faces l:inner-optic-layer .
l:mesonephric-trunk a:hasPart l:left-mesonephric-ridge, l:right-mesonephric-ridge ;
  a:hasCompartment l:{FRAGMENTS[3]} .
l:left-mesonephric-ridge skos:closeMatch fma:fma72171, obo:UBERON_0000080 ;
  a:borders l:{FRAGMENTS[3]} .
l:right-mesonephric-ridge skos:closeMatch fma:fma72171, obo:UBERON_0000080 ;
  a:borders l:{FRAGMENTS[3]} .
l:{FRAGMENTS[3]} a a:Compartment ; skos:closeMatch obo:UBERON_0003887 ;
  a:contentType l:TruncalCoelomicFluid ; a:contacts l:mesonephric-trunk ; a:occursInStage l:cs18 .
l:left-hand-plate skos:closeMatch fma:fma296794 .
l:right-hand-plate skos:closeMatch fma:fma296794 .
l:midsagittal-pharyngeal-foregut a:companionSection l:oblique-pharyngeal-foregut .
l:coronal-optic-otic-vesicles a:companionSection l:coronal-unilateral-optic-intraretinal-cleft .
"""
    for stage,(limits,notes) in STAGE_ROWS.items():
        text+=f'''l:cs{stage} a a:CarnegieStageReference ;
  a:ordinal {stage} ; a:crownRumpReferenceMillimetres "{limits[0]}–{limits[1]}" ;
  a:anatomicalCharacteristics "{notes}" .
'''
        if stage<18:
            text+=f"l:cs{stage} a:precedes l:cs{stage+1} .\n"
    for key,plane,index,label in PLANES:
        text+=f'''l:{key} a a:AnatomicalSection ; rdfs:label "{label}" ;
  a:sectionKey "{key}" ; a:sectionLumen l:{FRAGMENTS[index]} ;
  a:plane "{",".join(map(fmt,plane))}" ; a:occursInStage l:cs18 .
'''
    for key,plane in EXACT.items():
        text+=f'''l:{key} a a:ExactRosterControl ;
  a:exactPlane "{",".join(map(fmt,plane))}" .
'''
    text+=f"""l:oblique-pharyngeal-foregut a:rotationDegrees 45 ; a:planeConstantMetres {fmt(PLANES[0][1][3])} ;
  a:controlsFor l:midsagittal-pharyngeal-foregut ; a:reason "The exact plane crosses multiple named spaces" .
l:coronal-prosencephalic-mesencephalic a:parallelOffsetMetres 0.00137 ; a:rotationDegrees 0 .
l:coronal-unilateral-optic-intraretinal-cleft a:registeredAgainst l:coronal-optic-otic-vesicles ;
  a:parallelOffsetMetres -0.0014 ; a:rotationDegrees 0 ;
  a:reason "Registered optic wall retains the exact full-envelope intraretinal boundary while isolating its fine-scale cavity" .
"""
    return text

def overlay_shacl():
    return PREFIX+"""@prefix sh: <http://www.w3.org/ns/shacl#> .
l:SeriesShape a sh:NodeShape ; sh:targetClass a:HumanAnatomy ; sh:property l:SeriesStageCount .
l:SeriesStageCount sh:path a:hasStage ; sh:minCount 5 ; sh:maxCount 5 ; sh:nodeKind sh:IRI .
l:SectionShape a sh:NodeShape ; sh:targetClass a:AnatomicalSection ;
  sh:property l:OneCavity, l:OnePlane, l:OneStage .
l:OneCavity sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
l:OnePlane sh:path a:plane ; sh:minCount 1 ; sh:maxCount 1 .
l:OneStage sh:path a:occursInStage ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
l:CompartmentShape a sh:NodeShape ; sh:targetClass a:Compartment ; sh:property l:OneOccupancy .
l:OneOccupancy sh:path a:contentType ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
"""

def overlay_shex():
    return HEADER+f"""PREFIX a: <{NS}>
PREFIX xsd: <http://www.w3.org/2001/XMLSchema#>
<Series> {{ a:hasStage @<Stage> {{5}} ; a:primaryStage @<Stage> }}
<Stage> {{ a:ordinal xsd:integer ; a:anatomicalCharacteristics xsd:string ; a:precedes IRI ? }}
<Compartment> {{ a:contentType IRI ; a:contacts IRI }}
<AnatomicalSection> {{ a:sectionLumen @<Compartment> ; a:plane xsd:string ; a:occursInStage @<Stage> }}
"""

def overlay_rules():
    return PREFIX+"""{
  ?late a:hasPart ?part .
  ?part a:boundsCompartment ?cavity .
} => { ?late a:boundsCompartment ?cavity . } .
{
  ?earlier a:precedes ?middle .
  ?middle a:precedes ?later .
} => { ?earlier a:precedes ?later . } .
"""

def overlay_authorship():
    return PREFIX+f'''<{ASSET_IRI}> dct:creator <https://www.linkedin.com/in/ubiquitous/> ;
  dct:rights "{RIGHTS}" ; dct:license <{LICENSE_IRI}> ;
  a:rightsBasis "Moral and material interests of the author under UDHR Article 27(2) and ICESCR Article 15(1)(c)" .
'''

def overlay_manifest():
    parts="".join(f"  cs{stage}:\n    member: stages/cs{stage}.10d\n    reference_crl_mm: {list(bounds)}\n    landmarks: \"{notes}\"\n"
        for stage,(bounds,notes) in STAGE_ROWS.items())
    sections="".join(f"  {key}:\n    plane_abcd: {plane}\n    lumen: \"{CAVITIES[index]}\"\n    stage: CS18\n"
        for key,plane,index,label in PLANES)
    return HEADER+f"""schema: yaml-ld-q42/v2
id: "{ASSET_IRI}"
copyright: "{RIGHTS}"
license: "{LICENSE}"
license_iri: "{LICENSE_IRI}"
coordinate_unit: m
classification: human-developmental-reference-teaching-shape
primary_stage: CS18
geometry:
  primary: export/{SLUG}.10d
  field: export/{SLUG}.sdfb
  resolutions: [56, 48, 48, 48]
  narrow_band_voxels: 4
  regional_signed_fields: [registered_cranial_wall, registered_optic_cup, registered_mesonephric_trunk]
  mesonephric_crop_closure_planes_y_m: [-0.0095, 0.003]
  mesonephric_crop_registration: identical scored axial contours; finite end caps beyond the section
  mesonephric_anterior_refinement_m: [[-0.004, -0.010, 0.015], [0.004, -0.005, 0.020]]
  padding_m: 0.003
  primary_foregut_refinement_m: [[-0.009, 0.012, 0.010], [0.009, 0.028, 0.023]]
stage_series:
{parts}sections:
{sections}exact_controls:
  midsagittal-pharyngeal-foregut:
    plane_abcd: {EXACT[SECTION_KEYS[0]]}
    companion: {PLANES[0][0]}
    normal_rotation_degrees: 45
    reason: exact plane reaches competing internal spaces
  coronal-optic-otic-vesicles:
    plane_abcd: {EXACT[SECTION_KEYS[1]]}
    companion: {PLANES[2][0]}
    normal_rotation_degrees: 0
    offset_m: -0.0014
    reason: fine-calibre registered optic cup keeps optic and foregut pick groups distinct
  axial-mesonephric-coelom:
    plane_abcd: {EXACT[SECTION_KEYS[2]]}
    genuine_compartment: intraembryonic-truncal-coelom
multiscale_strata_l0_l6:
  L0: Signed continuous cavity fields
  L1: SKL2 static organ-region registration
  L2: Tissue bulk wall and epithelial support
  L3: Molecular kinetics outside model
  L4: Developmental fold, vesicle and plate differentiation
  L5: Outside model
  L6QuantumPhysics: Outside model
semantics:
  element: element.q42
  anatomy: {SLUG}.q42
"""

def overlay_species():
    return HEADER+"# Human Carnegie organogenesis series, CS14–CS18\n\n"+"\n\n".join(OPEN_SCOPE)+"\n\n"+"\n".join(
        f"- [{label}]({url})" for url,label in SOURCES)+"\n"

def prepare_overlay(ontology):
    folder=HERE/"canonical"
    docs={"source.vibe":(RUN/"field-0/source.vibe").read_text(encoding="utf-8"),
          "element.n3":overlay_n3(),"element.shacl.ttl":overlay_shacl(),"element.shex":overlay_shex(),
          "partonomy-rules.n3":overlay_rules(),"authorship.n3":overlay_authorship(),
          "rights/authorship.n3":overlay_authorship(),"manifest.q42.yaml":overlay_manifest(),"species.md":overlay_species()}
    for key,value in docs.items():
        write_text(folder/key,value)
    write_json(folder/"source-register.json",{**RIGHTS_JSON,"synth":pin(SYNTH),"ontology":ontology,
        "references":[{"title":title,"url":url,"scope":"Stage anatomy and morphologic orientation. Original editable geometry."} for url,title in SOURCES]})
    queries={
        "sections":f"SELECT ?key ?lumen ?plane WHERE {{ ?s <{NS}sectionKey> ?key . ?s <{NS}sectionLumen> ?lumen . ?s <{NS}plane> ?plane }}",
        "exactSections":f"SELECT ?control ?plane WHERE {{ ?control <{NS}exactPlane> ?plane }}",
        "stages":f"SELECT ?stage ?ordinal WHERE {{ ?stage <{NS}ordinal> ?ordinal }}",
        "triples":"SELECT ?s ?p ?o WHERE { ?s ?p ?o }",
    }
    graphs=[]
    for base in ("element",SLUG):
        vault=folder/f"{base}.q42"
        if not vault.exists():
            native(folder,["compile","--source",folder/"element.n3","--out",vault,"--format","n3"],folder/f"{base}-compile.log")
        rows={key:sparql_read(folder,vault,query) for key,query in queries.items()}
        assert sorted((row["?key"],row["?lumen"].strip("<>"),row["?plane"]) for row in rows["sections"])==sorted(
            (key,CAVITIES[index],",".join(map(fmt,plane))) for key,plane,index,_ in PLANES),rows["sections"]
        assert len(rows["exactSections"])==3 and len(rows["stages"])==5
        graphs.append({"vault":pin(vault),**rows})
    facts=[sorted(json.dumps(row,sort_keys=True) for row in graph["triples"]) for graph in graphs]
    assert facts[0]==facts[1] and facts[0]
    write_json(folder/"semantic-parity.json",{**RIGHTS_JSON,"parity":True,"tripleCount":len(facts[0]),"queries":queries,"graphs":graphs})
    return folder

if __name__=="__main__" and "semantics" in sys.argv:
    prepare_overlay(confirm_identity())

def oriented_components(path):
    points,faces,pitch=decoded_points(path)
    connected=defaultdict(set)
    for a,b,c in faces:
        connected[a].update((b,c))
        connected[b].add(c)
        connected[b].add(a)
        connected[c].update((a,b))
    todo=set(connected)
    groups=[]
    while todo:
        first=todo.pop()
        group={first}
        queue=[first]
        while queue:
            i=queue.pop()
            nearby=connected[i]&todo
            todo.difference_update(nearby)
            group.update(nearby)
            queue.extend(nearby)
        owned=[tuple(face) for face in faces if face[0] in group]
        volume=sum(dot(points[a],cross(points[b],points[c]))/6 for a,b,c in owned)
        groups.append((group,owned,volume))
    return points,pitch,groups

def register_component(primary,local,index):
    full,full_pitch,groups=oriented_components(primary)
    eye,eye_pitch,local_groups=oriented_components(local)
    candidates=[g for g in groups if g[2]<0]
    matching={
        1:lambda group:max(full[i][1] for i in group[0]),
        2:lambda group:min(full[i][0] for i in group[0]),
        3:lambda group:-min(full[i][1] for i in group[0]),
    }
    full_group,full_faces,_=max(candidates,key=matching[index])
    inner_group,inner_faces,_=next(g for g in local_groups if g[2]<0)
    tolerances=tuple(.52*(a+b)+1e-8 for a,b in zip(full_pitch,eye_pitch))
    cell=max(tolerances)
    bins=defaultdict(list)
    for i in full_group:
        bins[tuple(int(a//cell) for a in full[i])].append(i)
    mapping={}
    max_delta=[0.,0.,0.]
    for i in inner_group:
        position=eye[i]
        indexes=tuple(int(a//cell) for a in position)
        possible=[j for delta in product((-1,0,1),repeat=3)
            for j in bins[tuple(a+b for a,b in zip(indexes,delta))]
            if all(abs(a-b)<=m for a,b,m in zip(full[j],position,tolerances))]
        assert len(possible)==1,(position,possible,tolerances)
        j,=possible
        mapping[i]=j
        for axis in range(3):
            max_delta[axis]=max(max_delta[axis],abs(full[j][axis]-position[axis]))
    assert len(set(mapping.values()))==len(full_group)==len(inner_group)
    def normalize(indices):
        smallest=min(range(3),key=lambda i:indices[i])
        return indices[smallest:]+indices[:smallest]
    assert Counter(normalize(face) for face in full_faces)==Counter(
        normalize(tuple(mapping[v] for v in face)) for face in inner_faces)
    return {**RIGHTS_JSON,"pass":True,"fullEnvelope":pin(primary),"registeredLocalWall":pin(local),"compartmentIri":CAVITIES[index],
        "nativeOrientedFacesMatched":len(inner_faces),"verticesMatched":len(mapping),
        "maximumDiscrepancyMetres":max_delta,"quantizationAllowancesMetres":tolerances,
        "registration":"Identity frame and same oriented compartment boundary. The local carrier retains the original optic wall or the original outer head/trunk profile stations."}

def positive_component(path,position):
    origin,step,dims,refined,distance=read_field(path)
    distance=lru_cache(maxsize=None)(distance)
    seed=tuple(round((p-o)/spacing) for p,o,spacing in zip(position,origin,step))
    candidates=[]
    for shift in product((-1,0,1),repeat=3):
        index=tuple(a+b for a,b in zip(seed,shift))
        if all(0<=i<n for i,n in zip(index,dims)):
            candidates.append((distance(index),index))
    best,seed=max(candidates)
    assert best>0,(path,position,best)
    offsets=[tuple(sign*x for x in shift) for shift in product((0,1),repeat=3) if any(shift) for sign in (-1,1)]
    visited={seed}
    queue=deque([seed])
    while queue:
        current=queue.popleft()
        if any(i<=0 or i>=n-1 for i,n in zip(current,dims)):
            raise ValueError(f"Cavity seed {position} reaches the exterior in {path}")
        for shift in offsets:
            trial=tuple(a+b for a,b in zip(current,shift))
            if trial not in visited and distance(trial)>0:
                visited.add(trial)
                queue.append(trial)
    selected=tuple(o+i*h for o,i,h in zip(origin,seed,step))
    return {"source":pin(path),"effectiveDimensions":dims,"stepMetres":step,"refinementLevel":refined,
        "nativeVertex":seed,"modelSeedMetres":selected,"positiveSampleMetres":best,
        "positiveComponentVertices":len(visited),"reachesBoundary":False,"positiveGraphNeighbours":len(offsets)}

def register_truncal_section(primary,local):
    plane=EXACT["axial-mesonephric-coelom"]
    full=cut_contours(mesh_surface(primary),plane,include_tissue=True)
    cropped=cut_contours(mesh_surface(local),plane,include_tissue=True)
    assert full["openVertices"]==cropped["openVertices"]==0
    assert len(full["cavities"])==len(cropped["cavities"])==1
    original=full["cavities"][0]
    retained=cropped["cavities"][0]
    area=abs(original["areaMm2"]-retained["areaMm2"])
    distance=sqrt(sum((a-b)**2 for a,b in zip(original["centroidM"],retained["centroidM"])))
    assert area<.10 and distance<.00003,(full,cropped,area,distance)
    return {**RIGHTS_JSON,"pass":True,"fullEnvelope":pin(primary),"registeredLocalWall":pin(local),
            "compartmentIri":CAVITIES[3],"plane":plane,"fullNativeContours":full,"localNativeContours":cropped,
            "areaDifferenceMm2":area,"centroidDisplacementM":distance,"coordinateTransform":"identity",
            "sampleClosurePlanesYMetres":[-.0095,.003],
            "scope":"Same axial tissue and cavity contour from the authored source. The crop terminates outside the scored plane."}


def cavity_iri_gate(leaf,run):
    folder=HERE/"canonical"
    export=folder/"export"
    cbld=section_bytes(leaf,8)
    rig=section_bytes(leaf,16)
    version,_,count=unpack_from("<HHH",rig,4)
    assert cbld.startswith(b"CBLD") and rig.startswith(b"SKL2") and version==2 and count==17
    joints=[]
    for iri,parent in zip(CAVITIES,(1,2,3,4)):
        word=0xcbf29ce484222325
        for byte in iri.encode():
            word=((word^byte)*0x100000001b3)&0xffffffffffffffff
        word&=0x0fffffffffffffff
        key=word.to_bytes(8,"little")
        where=[pos for pos in range(32,len(rig)-8) if rig[pos:pos+8]==key]
        assert len(where)==1 and iri.encode() in cbld,(iri,where)
        assert unpack_from("<H",rig,where[0]+8)[0]==parent
        joints.append({"iri":iri,"parentIndex":parent,"idHex":f"{word:016x}","offset":where[0]})
    sources=[export/f"{stem}.10d" for stem in FRAGMENTS]
    fields=[export/f"{stem}.sdfb" for stem in FRAGMENTS]
    main_bytes=section_bytes(leaf,1)
    assert section_bytes(sources[0],1)==main_bytes
    assert all(section_bytes(source,24)==field.read_bytes() for source,field in zip(sources,fields))
    same_frame={**RIGHTS_JSON,"pass":True,"registeredSources":[register_component(leaf,sources[i],i) for i in (1,2)]+[register_truncal_section(leaf,sources[3])]}
    write_json(folder/"same-frame-optic-registration.json",same_frame)
    signed=[]
    for index,(field,target) in enumerate(zip(fields,TARGETS)):
        signed.append({"componentIri":CAVITIES[index],**positive_component(field,target)})
    origin,step,_,_,distance=read_field(fields[3])
    ridge_samples=[]
    for role,x in (("left-dorsal-mesonephric-ridge",-.0062),("coelomic-space-between-ridges",0),
                   ("right-dorsal-mesonephric-ridge",.0062)):
        location=(x,-.0054,.0078)
        value=tetra_sample(location,origin,step,distance)
        assert (value>0)==(x==0),(role,location,value)
        ridge_samples.append({"role":role,"positionM":location,"nativeSignedDistanceM":value})
    write_json(folder/"field-topology.json",{**RIGHTS_JSON,"pass":True,"distinctMeasuredRegions":signed,
        "exactAxialDorsalRidgeSamples":ridge_samples})
    roles=[]
    for key,plane,index,label in PLANES:
        path=export/"sections"/f"{key}.json"
        d=json.loads(path.read_text(encoding="utf-8"))
        role_groups=[group for group in d["pick_groups"] if group["surface_region"]==2]
        tissue=[group for group in d["pick_groups"] if group["surface_region"]==1]
        contour=cut_contours(mesh_surface(sources[index]),plane,include_tissue=True)
        assert d["source_sha256"]==sha(sources[index]) and all(abs(a-b)<1e-8 for a,b in zip(plane,d["plane_abcd"]))
        assert len(role_groups)==1 and role_groups[0]["iri"]==CAVITIES[index] and len(tissue)==1
        assert d["lumen_triangles"]>=350 and d["cut_wall_triangles"]>=200,(key,d)
        assert contour["openVertices"]==0 and len(contour["cavities"])==1,contour
        roles.append({"sectionKey":key,"plane_abcd":plane,"label":label,"source":pin(sources[index]),
            "sourceShaBound":True,"descriptor":pin(path),"reportedLumen":role_groups,"reportedWall":tissue,
            "nativeContours":contour,"wall_triangles":d["cut_wall_triangles"],"lumen_triangles":d["lumen_triangles"],
            "compartmentIri":CAVITIES[index],
            "rosterControl":(SECTION_KEYS[0],None,SECTION_KEYS[1],SECTION_KEYS[2])[index],
            "planeAngleDegrees":45 if index==0 else 0,
            "parallelOffsetMetres":(None,.00137,-.0014,0)[index]})
    receipt={**RIGHTS_JSON,"pass":True,"sourceContainers":[pin(s) for s in sources],
           "fullEnvelopeMeshSha256":sha256(main_bytes).hexdigest(),"cavityJointBindings":joints,
           "primaryJointCount":count,"sections":roles}
    write_json(folder/"cavity-iri-gate.json",receipt)
    return receipt



def reopen_overlay():
    folder = HERE/"canonical"
    main = folder/f"{SLUG}.hmc"
    strict = folder/"strict"/main.name
    strict.parent.mkdir(exist_ok=True)
    if not strict.exists():
        native(folder,["produce","--reopen",main,"--out",strict,"--export-dir",strict.parent/"export"],folder/"reopen.log")
    equal = sha(main)==sha(strict)
    assert equal
    return equal,strict


def preview_overlay():
    folder = HERE/"canonical"
    out = folder/"preview"
    if not out.exists():
        native(folder,["preview","--asset",folder/"export"/f"{SLUG}.10d","--out",out,
                       "--hmc",folder/f"{SLUG}.hmc","--asset-key",f"outputs/{SLUG}.10d"],folder/"preview.log")
    return out


def verify_overlay():
    folder = HERE/"canonical"
    result = native(folder,["verify-outputs",folder/"export"])
    report = json.loads(result.stdout)
    write_json(folder/"verify-native.json",{**RIGHTS_JSON,**report})
    assert report["overall_technical_status"]=="pass", report
    return folder/"verify-native.json"


def validate_overlay(leaf):
    folder = HERE/"canonical"
    _,_,lo,hi = mesh_sections(leaf)
    fields = {
        "height_or_length_m": (hi[1]-lo[1],"Derived"),
        "body_mass_kg": (None,"Unknown"),
        "cortical_bmd_g_cm3": (None,"Unknown"),
        "kinematic_solver_regime": ("Static SKL2 topology register","ModelAssumption"),
        "joint_swing_twist_limits": ([0,0,0,0],"ModelAssumption"),
        "musculotendon_actuation_pathways": (None,"Unknown"),
        "multiscale_strata_l0_l6": (["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"),
    }
    payload = {"subject_class":"HumanAnatomy","asset_10d_path":str(leaf),
        "fields":[{"name":name,"value":value,"claim_basis":basis} for name,(value,basis) in fields.items()],
        "data_ttl":(folder/"element.n3").read_text(encoding="utf-8"),
        "shapes_ttl":(folder/"element.shacl.ttl").read_text(encoding="utf-8")}
    payload["fields"].append({
        "name":"histological_boundary_description",
        "value":"Carnegie staged craniofacial, neural, optic, coelomic and limb plate development",
        "claim_basis":"Described",
        "references":[{"source_id":url,"kind":"bookmark_iri","observation_method":"Histological reference"} for url,_ in SOURCES],
    })
    shapes = []
    for fragment,iri,ontology_ref in zip(FRAGMENTS,CAVITIES,(OBO+"UBERON_0001041",FMA_NS+"296970",OBO+"UBERON_0003072",OBO+"UBERON_0003887")):
        encoded = (folder/"export"/f"{fragment}.10d").read_bytes()
        table,count = unpack_from("<II",encoded,56)
        offset = next(unpack_from("<I",encoded,table+24*i+4)[0] for i in range(count)
                      if encoded[table+24*i]==24)
        shapes.append({"node_id":iri,"shape":"AnatomicalCavity","did":iri,"ontology_ref":ontology_ref,
            "stream_state":"LoadedHmcPayload","sdf_buffer_offset":offset,"ten_d_vector_ref":f"outputs/{fragment}.10d"})
    payload["shex_nodes"] = shapes
    calls = [
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2024-11-05",
            "capabilities":{},"clientInfo":{"name":PRODUCER,"version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":payload}},
    ]
    assert sha(SYNTH)==SYNTH_SHA
    env = dict(os.environ,SYNTH_INPUT_ROOT=r"C:\github",SYNTH_OUTPUT_ROOT=str(HERE))
    result = subprocess.run([str(SYNTH),"mcp"],cwd=HERE,env=env,input="\n".join(map(json.dumps,calls))+"\n",
                            capture_output=True,encoding="utf-8",timeout=180,check=True)
    response = next(message for line in result.stdout.splitlines() if line.startswith("{")
                    and (message:=json.loads(line)).get("id")==2)
    write_json(folder/"parameter-ledger.json",{**RIGHTS_JSON,"subjectClass":"HumanAnatomy","fields":payload["fields"],
        "geometry":{"teachingMagnification":"Shared comparative embryo teaching scale","microcompartmentThickness":"Exaggerated for native sampling"}, "shexSamples":shapes})
    write_json(folder/"model-validation.json",{**RIGHTS_JSON,"response":response})
    assert "error" not in response and not response["result"].get("isError"), response
    content = response["result"].get("structuredContent") or json.loads(response["result"]["content"][0]["text"])
    assert content.get("status")=="pass", content
    return content

def produce_overlay():
    folder=HERE/"canonical"
    export=folder/"export"
    main=folder/f"{SLUG}.hmc"
    pairs=[]
    for name in ("field-0","field-1-head","field-2","field-3-trunk-tight","details","digital-plates"):
        source=RUN/name
        for file in sorted((source/"export").rglob("*")):
            if file.is_file() and (file.suffix in (".sdfb",".10d") or file.parent.name=="sections"):
                pairs.append((file.relative_to(source/"export").as_posix(),file))
        pairs.append((f"authoring/{name}.vibe",source/"source.vibe"))
    pairs.append(("authoring/native-geometry.vibe",GEOMETRY/"source.vibe"))
    for rel in ("source.vibe","element.n3","element.q42",f"{SLUG}.q42","element.shacl.ttl",
            "element.shex","partonomy-rules.n3","authorship.n3","rights/authorship.n3","manifest.q42.yaml",
            "species.md","source-register.json","semantic-parity.json"):
        pairs.append((rel,folder/rel))
    rows=[]
    args=[]
    for index,(key,source) in enumerate(pairs):
        kind=source.suffix.lstrip(".")
        if kind in ("shex","md"):
            kind="text"
        rows.append(f'{{key: "{key}", kind: "{kind}", input: "binding-{index}"}}')
        args.extend(["--input",f"binding-{index}",kind,source])
    pack=HEADER.replace("# ","// ")+"let mut asset = {files: [\n"+",\n".join(rows)+"\n]};\n"
    write_text(folder/"repack.vibe",pack)
    preflight((folder/"repack.vibe").read_text(encoding="utf-8"))
    if not main.exists():
        native(folder,["produce","--profile","files","--quality-profile","production16",
            "--source",folder/"repack.vibe","--out",main,"--export-dir",export,*args],folder/"produce.log")
    verified=verify_hmc_members(main,export,[key for key,_ in pairs])
    write_json(folder/"hmc-member-evidence.json",{**RIGHTS_JSON,"members":verified})
    leaf=export/f"{SLUG}.10d"
    field=export/f"{SLUG}.sdfb"
    return identity_from_10d(leaf),leaf,field,main

def stage_series_metrics():
    folder=HERE/"canonical"
    registered=folder/"export/stages"
    stages=[]
    for stage,limits_and_notes in STAGE_ROWS.items():
        source=registered/f"cs{stage}.10d"
        topo=topology_probe(source)
        assert no_edge_faults(topo) and len(topo["components"])==1 and topo["components"][0]["signedVolumeMm3"]>0,topo
        _,_,low,high=mesh_sections(source)
        limits,notes=limits_and_notes
        stages.append({"stage":f"CS{stage}","nativeMesh":pin(source),"displayExtentsMetres":[b-a for a,b in zip(low,high)],
            "triangleCount":topo["triangles"],"anatomicalCrownRumpReferenceMm":limits,
            "clinicalAnalyticalScope":"Reference stage morphology. Display extents are not donor or crown–rump measurements.",
            "anatomicalLandmarks":notes})
    assert all(front["displayExtentsMetres"][1]<next["displayExtentsMetres"][1]
               for front,next in zip(stages,stages[1:]))
    result={**RIGHTS_JSON,"pass":True,"series":stages}
    write_json(folder/"developmental-series.json",result)
    return result

VISUAL_CASES = (
    ("controls/midsagittal-pharyngeal-foregut.10d","side","The exact section preserves the cranial–truncal relation and shows more than one internal space."),
    ("controls/coronal-optic-otic-vesicles.10d","front","The exact coronal tissue control remains separate from the registered optic-only positive pick."),
    ("details/registered-optic-lens-and-otic-context.10d","three-quarter","The registered optic cup wraps the neighboring lens form, with the otic vesicle separate and caudoposterior."),
    ("details/paired-mesonephric-ridges.10d","front","The isolated teaching detail depicts paired longitudinal mesonephric tissue. Exact axial signed samples independently verify the dorsal primary ridges beside coelomic space."),
    ("details/foregut-and-pouches.10d","front","Ventral foregut cast preserves bilateral epithelial pouch relief."),
    ("details/cs14-open-lens-pit.10d","side","The stage 14 lens pit has a patent central invagination and continuous lip."),
    ("details/cs15-lens-vesicle-dissection.10d","front","The closed stage 15 lens vesicle has a hollow interior exposed by the teaching cut."),
    ("details/cs18-lens-fiber-stage.10d","three-quarter","The late series represents cavity filling by primary lens fiber tissue."),
    ("details/optic-cup-sectional.10d","front","The section shows the folded optic wall apart from the separate lens vesicle."),

)
def preview_records():
    folder=HERE/"canonical"
    observations=[
        "The front view shows bilateral attached limb plates and the retained juvenile facial and pharyngeal contour.",
        "The side view shows the proportionally large cranial dome, ventral prominence and curled caudal axis.",
        "The three-quarter view shows the adjacent head and trunk domains, connected limb plates and retained dorsal outline.",
        "Stage overlays trace progression from early limb buds to broader distal plates and incipient hand and foot relief.",
    ]
    supplements=[{"model":pin(folder/"export"/model),
                   "image":pin(RUN/"details"/(Path(model).stem+"-preview")/(angle+"-view-assumed.png")),
                   "observation":comment} for model,angle,comment in VISUAL_CASES]
    for stage,kind in ((14,"upper"),(15,"upper"),(17,"upper"),(18,"upper"),(18,"lower")):
        name=f"cs{stage}-{kind}-right"
        supplements.append({"model":pin(folder/"export/digital-plates"/(name+".10d")),
            "image":pin(RUN/"digital-plates"/(name+"-preview")/"front-view-assumed.png"),
            "observation":"Native stage-linked distal limb profile with stage-specific pad and ray relief."})
    for stage,(reference,notes) in STAGE_ROWS.items():
        supplements.append({"model":pin(folder/"export/stages"/f"cs{stage}.10d"),
            "image":pin(RUN/"details"/f"cs{stage}-preview/three-quarter-view-assumed.png"),"observation":notes})
    result={**RIGHTS_JSON,"reviewed":True,"observations":observations,
        "primaryViews":[pin(folder/"preview"/f"{angle}-view-assumed.png") for angle in ("front","side","three-quarter")],
        "supplementaryViews":supplements}
    write_json(folder/"producer-visual-review.json",result)
    return result

def write_handoff(meta,leaf,field,hmc,match,strict,preview,verify_log,cuts,receipt,cavity_gate):
    folder=HERE/"canonical"
    paths=[Path(__file__),leaf,field,hmc,strict,preview/"review-receipt.json",verify_log,receipt,
        folder/"element.q42",folder/f"{SLUG}.q42",folder/"model-validation.json",folder/"parameter-ledger.json",
        folder/"manifest.q42.yaml",folder/"element.n3",folder/"element.shacl.ttl",folder/"element.shex",
        folder/"partonomy-rules.n3",folder/"authorship.n3",folder/"rights/authorship.n3",folder/"species.md",
        folder/"repack.vibe",folder/"source.vibe",folder/"semantic-parity.json",folder/"source-register.json",
        folder/"hmc-member-evidence.json",folder/"same-frame-optic-registration.json",folder/"field-topology.json",
        folder/"developmental-series.json",folder/"cavity-iri-gate.json",GEOMETRY/"geometry-gate.json",
        GEOMETRY/"source.vibe",GEOMETRY/"export/wall_mesh.10d",GEOMETRY/"export/optic_slit.10d"]
    paths.extend(folder/"export"/f"{fragment}.{suffix}" for fragment in FRAGMENTS for suffix in ("10d","sdfb"))
    paths.extend(folder/"export/sections"/f"{key}.json" for key,_,_,_ in PLANES)
    paths.extend(RUN/stem/"source.vibe" for stem in ("field-0","field-1-head","field-2","field-3-trunk-tight","details","digital-plates"))
    paths.extend(path for sub in ("stages","controls","details","digital-plates") for path in (folder/"export"/sub).glob("*.10d"))
    paths.extend(Path(rec["path"]) for rec in cuts["primaryViews"])
    paths.extend(Path(rec["image"]["path"]) for rec in cuts["supplementaryViews"])
    observations=[
        "Five separately retained Carnegie envelopes preserve stage differences in arch contours, relative limb plates and late digital relief.",
        "The foregut has a pouch-bearing finite cast. The exact midsagittal control intersects multiple named spaces. Its labeled companion isolates the true foregut at a 45-degree rotation.",
        "The registered 48-grid optic-only carrier contains the identical oriented intraretinal boundary embedded in the complete embryo. The coronal optic companion isolates the true optic cleft independently of lens and otic context.",
        "The exact axial mesonephric control picks the real CS18 coelomic space under its own fourth IRI, with paired bordering mesonephric ridge tissue.",
        "The full embryo native mesh retains the four enclosed anatomical sample boundaries and seals all four IRIs in CBLD with native SKL2 children.",
    ]
    data={**RIGHTS_JSON,"schema":"qualia.anatomy.producer-handoff/v1","job":JOB,"assetId":ASSET_IRI,
        "producer":PRODUCER,"candidateRun":"canonical","geometryAttempt":ATTEMPT,"hmc":str(hmc),
        "candidateMember":f"outputs/{SLUG}.10d","fieldMember":f"outputs/{SLUG}.sdfb",
        "meshTriangleCount":meta["mesh_triangle_count"],"reopenMatch":match,"sections":cavity_gate["sections"],
        "exactControls":EXACT,"observations":observations,"openScope":OPEN_SCOPE,
        "nativeReview":cuts["observations"],"artifacts":[pin(p) for p in sorted(set(paths))]}
    handoff=HERE/"producer-handoff.json"
    write_json(handoff,data)
    assert handoff.stat().st_size>=2000
    return handoff

def finish():
    meta,leaf,field,hmc=produce_overlay()
    assert meta["has_holo"] and meta["has_sdfb"] and meta["has_cbld"] and meta["has_skl2"] and not meta["has_aref"]
    assert meta["mesh_triangle_count"]>=4500
    match,strict=reopen_overlay()
    preview=preview_overlay()
    verify=verify_overlay()
    validation=validate_overlay(leaf)
    assert validation["shacl_extension_validation"]["conforms"]
    cavity_gate=cavity_iri_gate(leaf,ATTEMPT)
    stage_series_metrics()
    if "reviewed" in sys.argv:
        cuts=preview_records()
        handoff=write_handoff(meta,leaf,field,hmc,match,strict,preview,verify,cuts,
                              HERE/"canonical/producer-visual-review.json",cavity_gate)
        print(handoff,sha(handoff),flush=True)

if __name__=="__main__" and "finish" in sys.argv:
    finish()

def plate_profile(stage,kind):
    s=(.43,.55,.67,.80,1.0)[stage-14]
    maturity=(stage-14)/4
    upper=kind=="upper"
    y_axis=3.9 if upper else -17.8
    z_axis=15.2 if upper else 9.6
    hand_width=2.9+1.3*maturity if upper else 2.15+1.1*maturity
    ray_era=(stage>=16) if upper else stage>=18
    samples=[(0,1.90,1.28),(.10,2.36,1.61),(.23,2.68,1.82),(.38,2.58,1.71),
             (.51,2.12,1.46),(.62,2.08,1.25),(.71,2.64,1.24),(.80,3.15,1.26),
             (.87,3.05,1.21),(.931,2.62,1.12),(.968,1.94,.87),(.991,.93,.53),(1,.48,.36)]
    rows=[]
    for t,span,depth in samples:
        x=10+(12.5+7.5*maturity if upper else 8.5+8.8*maturity)*t
        center_y=y_axis-6.3*t+1.85*sin(pi*1.3*t)
        center_z=z_axis+5.8*t+1.7*sin(pi*t)
        row=[]
        for i in range(56):
            a=2*pi*i/56+.022
            width=span*(1+.32*maturity*bump(t-.82,.15))*hand_width/3.55
            z=depth*cos(a)
            if ray_era:
                z+=max(0,cos(a))**.8*.35*(.6+.5*maturity)*bump(t-.86,.18)*cos(5*pi*sin(a))
            y=width*sin(a)
            row.append((s*x*.001,s*(center_y+y)*.001,s*(center_z+z)*.001))
        rows.append(row)
    return rows

def digital_plates():
    rows=[HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    entries={}
    for stage in range(14,19):
        for kind in ("upper","lower"):
            key=f"cs{stage}-{kind}-right"
            handle=key.replace("-","_")
            rows.append(loft_invoke(handle,vibe_sections(plate_profile(stage,kind)),samples=3))
            rows.append(compile_mesh(handle+"_leaf",handle,key))
            entries[f"digital-plates/{key}.10d"]=handle+"_leaf"
    root=RUN/"digital-plates"
    export=run_native_source(root,file_bank(rows,entries))
    for stage,kind in ((14,"upper"),(15,"upper"),(17,"upper"),(18,"upper"),(18,"lower")):
        key=f"cs{stage}-{kind}-right"
        output=root/(key+"-preview")
        if not output.exists():
            native(root,["preview","--asset",export/"digital-plates"/(key+".10d"),"--out",output],root/(key+"-preview.log"))

if __name__=="__main__" and "plates" in sys.argv:
    digital_plates()



if __name__=="__main__" and "cold-control" in sys.argv:
    print(seal_pass(0,refine=False),flush=True)

if __name__=="__main__" and "regional" in sys.argv:
    with ThreadPoolExecutor(max_workers=2) as pool:
        print(list(pool.map(seal_pass,(1,3))),flush=True)

if __name__=="__main__" and "trunk-tight" in sys.argv:
    print(seal_pass(3),flush=True)
