"""Reassemble and verify the archived notes. No extraction or code execution."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
from io import BytesIO
root=Path(__file__).resolve().parent
for line in (root/'SHA256SUMS').read_text().splitlines():
    digest,name=line.split()
    target=root/name
    data=(b''.join((root/f'M60.part-{i:02}').read_bytes() for i in range(10))
          if name=='Speicher-M60.zip' else target.read_bytes())
    if sha256(data).hexdigest()!=digest: raise ValueError(name)
    with ZipFile(BytesIO(data)) as z:
        if z.testzip() is not None: raise ValueError('CRC failure')
        print(name,len(z.namelist()),'entries verified')
    if not target.exists(): target.write_bytes(data)
    elif target.read_bytes()!=data: raise FileExistsError(target)
