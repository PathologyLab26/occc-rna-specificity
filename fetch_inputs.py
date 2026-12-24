"""Optional HTTPS retrieval of the specific public files in three frozen manifests.

The default is a dry run. Passing --download is an explicit request. Use sources
only under the terms of the original providers. This tool does not supply
credentials or accept a changed file as a match. It never sends local files.
"""
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit
from urllib.request import Request, build_opener, HTTPRedirectHandler
import argparse, contextlib, hashlib, os, tempfile, time, struct, zlib
from concurrent.futures import ThreadPoolExecutor
from http.client import HTTPException
from urllib.error import HTTPError
from verify import digest, table
ROOT = Path(__file__).resolve().parent
CATALOG = {'data': 'support/inputs.csv', 'counts': 'support/count_sources.csv',
           'extra': 'context/sources.csv'}


class SecureRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if urlsplit(newurl).scheme != 'https':
            raise ValueError('Refusing redirect without HTTPS')
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def target_for(base, name):
    name = PurePosixPath(name)
    if name.is_absolute() or any(z in str(name) for z in (':', '\\')) or '..' in name.parts:
        raise ValueError('Unexpected relative path')
    p = base.joinpath(name)
    if not p.resolve().is_relative_to(base) or p.is_symlink():
        raise ValueError('Unexpected destination')
    return p



def retrieve_range(uri,start,end,size):
    headers={'Range': f'bytes={start}-{end}', 'Accept-Encoding':'identity',
             'User-Agent':'OCCC-Research-Reconstruction/1.0'}
    for attempt in range(4):
        try:
            with build_opener(SecureRedirect()).open(Request(uri,headers=headers),timeout=180) as r:
                required = f'bytes {start}-{end}/{size}'
                if r.status != 206 or r.headers.get('Content-Range') != required:
                    if uri == OV511_URL:
                        raise ValueError('Manually extract the four OV511 members as described in the README.')
                    raise ValueError('Byte range unavailable. Retry with --single-stream.')
                buf = r.read(end-start+2)
                if len(buf) != end-start+1:
                    raise OSError('Incomplete range')
                return buf
        except (OSError, HTTPException) as exc:
            if attempt == 3 or (isinstance(exc, HTTPError) and exc.code < 500 and exc.code not in (408,429)):
                raise
            delay = (5,15,45)[attempt]
            if isinstance(exc, HTTPError) and exc.code == 429:
                retry = exc.headers.get('Retry-After','')
                delay = max(delay, int(retry) if retry.isdigit() else 60)
            time.sleep(delay)


def resume(p,uri,size,checksum,workers):
    # A local partial file is never used for analysis. Always verify the final bytes.
    part=p.with_name('.'+p.name+'.'+checksum[:12]+'.part')
    if part.is_symlink() or part.exists() and (not part.is_file() or part.stat().st_nlink>1):
        raise ValueError('Unexpected partial file')
    start=part.stat().st_size if part.exists() else 0
    if start>size:
        raise ValueError('Oversized partial file, please inspect it')
    block=2*1024*1024
    print(f'Resumable transfer {p.name}, {start} / {size} bytes',flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool, part.open('ab') as f:
        for pos in range(start,size,workers*block):
            jobs=[pool.submit(retrieve_range,uri,j,min(size,j+block)-1,size)
                  for j in range(pos,min(size,pos+workers*block),block)]
            for job in jobs:
                f.write(job.result())
                f.flush()
            if (pos-start)//(workers*block)%8==0:
                print(p.name,f.tell(),'/',size,flush=True)
    if part.stat().st_size!=size or digest(part)!=checksum:
        raise ValueError('Unmatched download. Inspect partial file '+part.name)
    install(part,p)


def install(tmp,p):
    try:
        os.link(tmp,p)
    except FileExistsError:
        raise
    except OSError:
        # Drives such as exFAT may not support hard links.
        with tmp.open('rb') as r, p.open('xb') as w:
            try:
                while chunk := r.read(1024*1024):
                    w.write(chunk)
                w.flush()
            except BaseException:
                w.close()
                p.unlink()
                raise
    tmp.unlink()

# Four inputs are members of a single ZIP, rather than standalone resources.
# Zenodo 17418856. Offsets refer to the immutable version in this record.
OV511_URL = 'https://zenodo.org/api/records/17418856/files/OV511_Visium_data-files.zip/content'
OV511_TOTAL = 3056937949
# ZIP local header, start of DEFLATE data, final data byte, CRC-32
OV511_MEMBERS = {
    'OV511_scalefactors_json.json': (3031260315, 3031260429, 3031260557, 0x2c6782bb),
    'OV511_filtered_feature_bc_matrix.h5': (3031260574, 3031260695, 3038738080, 0x4b785924),
    'OV511_tissue_hires_image.png': (3038738097, 3038738211, 3056532377, 0x8369aef8),
    'OV511_tissue_positions.csv': (3056532394, 3056532506, 3056937086, 0x46b5abd4),
}


def ov511_bytes(name, size, checksum, workers):
    """Read an exact ZIP member without extracting any other files."""
    if name not in OV511_MEMBERS or size > 20_000_000:
        raise ValueError('Unrecognized archive member')
    h, start, last, crc = OV511_MEMBERS[name]
    block = 2*1024*1024
    def piece(i):
        return retrieve_range(OV511_URL, i, min(last, i+block-1), OV511_TOTAL)
    with ThreadPoolExecutor(max_workers=max(workers, 1)) as pool:
        packed = b''.join(pool.map(piece, range(h, last+1, block)))
    magic, _, flags, method = struct.unpack_from('<I3H', packed)
    nl, el = struct.unpack_from('<2H', packed, 26)
    expected = ('OV511_Visium_data-files/' + name).encode('ascii')
    if (magic != 0x04034b50 or method != 8 or flags & 1 or
            packed[30:30+nl] != expected or h + 30 + nl + el != start):
        raise ValueError('Unexpected ZIP member header')
    d = zlib.decompressobj(-15)
    raw = d.decompress(packed[start-h:], size+1)
    if (not d.eof or d.unconsumed_tail or d.unused_data or len(raw) != size or
            zlib.crc32(raw) != crc or hashlib.sha256(raw).hexdigest() != checksum):
        raise ValueError('Archive member validation failed')
    return raw


def obtain(p, uri, size, checksum, workers):
    parts = urlsplit(uri)
    if parts.scheme != 'https' or not parts.hostname or parts.username or parts.password:
        raise ValueError('Use a public HTTPS source')
    req = Request(uri, headers={'User-Agent': 'OCCC-Research-Reconstruction/1.0',
                                'Accept-Encoding': 'identity'})
    p.parent.mkdir(exist_ok=True, parents=True)
    if uri == OV511_URL:
        try:
            raw = ov511_bytes(p.name, size, checksum, workers)
        except zlib.error as exc:
            raise ValueError('Inconsistent OV511 deflate stream') from exc
        tmp = None
        try:
            with tempfile.NamedTemporaryFile(dir=p.parent, delete=False) as f:
                tmp = Path(f.name)
                f.write(raw)
            install(tmp, p)
        finally:
            if tmp is not None:
                with contextlib.suppress(FileNotFoundError):
                    tmp.unlink()
        return
    if workers and size >= 30_000_000:
        return resume(p,uri,size,checksum,workers)
    tmp = None
    try:
        h = hashlib.sha256()
        n = 0
        with build_opener(SecureRedirect()).open(req, timeout=180) as r:
            with tempfile.NamedTemporaryFile(dir=p.parent, delete=False) as f:
                tmp = Path(f.name)
                while chunk := r.read(1024*1024):
                    n += len(chunk)
                    if n > size:
                        raise ValueError('Source exceeds expected length')
                    f.write(chunk)
                    h.update(chunk)
        if n != size or h.hexdigest() != checksum:
            raise ValueError(f'Unmatched source, {n} bytes, SHA-256 {h.hexdigest()}')
        install(tmp,p)
    finally:
        if tmp is not None:
            with contextlib.suppress(FileNotFoundError):
                tmp.unlink()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path, help='Outside this repository. Uses data/, counts/ and extra/ within it.')
    p.add_argument('--group', choices=CATALOG)
    p.add_argument('--file', help='Exact relative_path in the chosen group')
    p.add_argument('--download', action='store_true', help='Attempt a download of each missing file')
    p.add_argument('--example',action='store_true',help='Only the two workbooks for quick_check.py')
    p.add_argument('--workers',type=int,choices=(1,2,3),default=1,help='Concurrent byte ranges for large files')
    p.add_argument('--single-stream',action='store_true',help='Use complete downloads for large single files. The OV511 archive always needs ranges.')
    args = p.parse_args()
    if args.example:
        if args.group or args.file:
            p.error('Use --example without --group or --file')
        args.group = 'data'
    if args.file and not args.group:
        p.error('Use --file with --group')
    root = args.root.resolve()
    if root.is_relative_to(ROOT):
        p.error('Choose a separate directory outside the repository')
    n = present = fetched = failed = total = 0
    for k in ([args.group] if args.group else CATALOG):
        base = (root/k).resolve()
        if base.parent != root or base.is_relative_to(ROOT):
            p.error('Unexpected destination')
        for row in table(ROOT/CATALOG[k]):
            name = row['relative_path']
            if args.example and not (name.startswith('02_Struzinska/') and name.endswith('.xlsx')):
                continue
            if args.file and args.file != name:
                continue
            n += 1
            size = int(row['file_bytes'])
            total += size
            ident = row['observed_SHA256'].lower()
            dest = target_for(base, name)
            try:
                if dest.exists():
                    if dest.stat().st_size != size or digest(dest) != ident:
                        raise ValueError('Existing file differs. Left in place.')
                    present += 1
                elif args.download:
                    obtain(dest, row.get('url') or row['retrieval_url'], size, ident, 0 if args.single_stream else args.workers)
                    fetched += 1
                    print('Verified', k, name, flush=True)
                else:
                    print('Missing', k, name, size)
            except (OSError, ValueError, HTTPException) as exc:
                failed += 1
                print('Check source manually', k, name, str(exc), flush=True)
    if not n:
        p.error('No matching file')
    print(f'{n} listed, {total} bytes, {present} present, {fetched} downloaded, {failed} failed')
    if not args.download:
        print('Dry run. No requests made.')
    if failed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
