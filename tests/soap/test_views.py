import re

import pytest

from tests.genomes.conftest import *

ENVELOPE = """<soapenv:Envelope
    xmlns:soapenv="http://schemas.xmlsoap.org/soap/envelope/"
    xmlns:c="spyne.examples.django">
  <soapenv:Body>{}</soapenv:Body>
</soapenv:Envelope>"""


def call(client, url, body):
    resp = client.post(url, ENVELOPE.format(body), content_type="text/xml")
    return resp.status_code, resp.content.decode("utf-8")


@pytest.mark.django_db
def test_wsdl(client):
    resp = client.get("/soap/targets/service.wsdl?wsdl")
    assert resp.status_code == 200
    assert b"get_targets_by_panel" in b"".join(resp)


@pytest.mark.django_db
def test_hello_world(client):
    status, content = call(
        client, "/soap/hello_world/",
        "<c:say_hello><c:name>Bob</c:name><c:times>2</c:times></c:say_hello>")
    assert status == 200
    assert content.count("Hello, Bob") == 2


@pytest.mark.django_db
def test_genomic_sequence(client, hg19_chromosome):
    methods = client.get("/soap/targets/?wsdl")
    wsdl = b"".join(methods).decode("utf-8")
    assert "locate_genomic_sequence" in wsdl
    seq = hg19_chromosome.getdna(81316131, 81316160)
    status, content = call(client, "/soap/targets/", """
        <c:locate_genomic_sequence>
          <c:assembly_name>hg19</c:assembly_name>
          <c:chromosome_name>X</c:chromosome_name>
          <c:start_index>81316129</c:start_index>
          <c:end_index>81316158</c:end_index>
          <c:sequence>{}</c:sequence>
        </c:locate_genomic_sequence>""".format(seq))
    assert status == 200
    assert re.findall(r">(\d+)<", content) == ["81316131", "81316160"]
