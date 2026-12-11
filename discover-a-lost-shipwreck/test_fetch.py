"""Exercise interrupt and resume locally, without requesting remote files."""
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import requests
import fetch


class Response:
    def __init__(self, status, payload, failed=False):
        self.status_code=status
        self.payload=payload
        self.failed=failed
        self.headers={'Content-Length':str(len(payload)), 'ETag':'"stable"'}
        if status==206:
            self.headers['Content-Range']=f'bytes 16-{15+len(payload)}/{16+len(payload)}'

    def __enter__(self):
        return self

    def __exit__(self,*args):
        pass

    def raise_for_status(self):
        pass

    def iter_content(self,size):
        if self.failed:
            yield self.payload[:16]
            raise requests.exceptions.ConnectionError
        yield self.payload


class Resume(unittest.TestCase):
    def replay(self,status):
        a=io.BytesIO()
        with ZipFile(a,'w') as z:
            z.writestr('demo','a small byte sequence')
        data=a.getvalue()
        parts=[Response(200,data,True),Response(status,data[16:] if status==206 else data)]
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as td, patch.object(fetch,'CACHE',Path(td)), \
             patch.object(fetch.time,'sleep'),patch.object(fetch.session,'get',side_effect=parts) as mock:
            dst=fetch.get('ok.zip','https://example.invalid')
            self.assertEqual(dst.read_bytes(),data)
            self.assertEqual(mock.call_args.kwargs['headers']['Range'],'bytes=16-')

    def test_resume(self):
        self.replay(206)

    def test_restart(self):
        self.replay(200)


if __name__=='__main__':
    unittest.main()
