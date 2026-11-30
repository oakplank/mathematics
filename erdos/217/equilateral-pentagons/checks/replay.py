"""Rebuild and check both unrestricted-angle certificates from their input equations."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter

import flint

BASE=Path(__file__).resolve().parent
PARENT=BASE.parent/"geometry"
SOURCES={
    "pentagon_curves.py":"7299b12fe8dc97b4e423a9887c016351eb0803260b130b9751867f0516ff7da5",
    "right_angle_exceptions.py":"54cb30f2df795647427fb6a4558fcca961697c7e556c9e46d9c0e26552e0e20c",
    "pentagon_ambiguity.py":"cff897dc92aa9c1478af3b7b49d029f72082371d5bff0b6aad8f7a6d2fe4f56d",
    "eighteen.py":"f88a800f453d6a75edf19bb37c9c80b2f6127dc575f96b399efe50054820294b",
}


def command(script,*args):
    run=subprocess.run([sys.executable,"-B","-u",script,*args],cwd=BASE,text=True,
                       capture_output=True)
    if run.returncode:
        raise RuntimeError(f"{script} {args}\n{run.stdout}{run.stderr}")
    return "$ "+" ".join((script,*args))+"\n"+run.stdout


def pipeline(audit):
    flags=["--audit"] if audit else []
    tag="audit-" if audit else ""
    steps=[("project.py",*flags),("curves.py",*flags),("isolated.py",*flags),
           ("isolated.py","--switch",*flags),("crossings.py",*flags)]
    steps += [("certify.py",tag+name+"isolated-remainder.json")
              for name in ("","switch-","curve-")]
    out=[]
    for s in steps:
        out.append(command(*s))
        print(tag+s[0], " ".join(s[1:]),"passed",flush=True)
    return "".join(out)


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    start=perf_counter()
    log=[f"Python {platform.python_version()}, python-flint {flint.__version__}\n"]
    for file,digest in SOURCES.items():
        data=(PARENT/file).read_bytes()
        # Git on Windows can translate line endings on checkout.
        assert digest in {hashlib.sha256(v).hexdigest() for v in
                          (data,data.replace(b"\r\n",b"\n"),data.replace(b"\r\n",b"\n").replace(b"\n",b"\r\n"))},file
        log.append(digest+"  "+file+"\n")
    log.extend(command(s) for s in ("controls.py","graphs.py","sharp.py"))
    with ThreadPoolExecutor(max_workers=2) as pool:
        log.extend(pool.map(pipeline,(False,True)))
    primary,audit=(json.loads((BASE/(tag+"curves.json")).read_text())[0] for tag in ("","audit-"))
    assert primary==audit and len(primary)==17
    words=[{tuple(r) for r,fs,a,b in json.loads((BASE/(tag+"projection.json")).read_text())}
           for tag in ("","audit-")]
    assert words[0]==words[1] and len(words[0])==1223
    log.append(f"Identical 17 moving-curve role sets and 1223 input words. Both checks exclude four missed vertices.\n"
               f"Elapsed wall time {perf_counter()-start:.1f} seconds.\n")
    (BASE/"replay.log").write_text("\n".join(log),encoding="utf8")
    print(log[-1],end="")


if __name__=="__main__":
    run()
