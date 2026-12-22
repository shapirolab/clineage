import csv
import io
import json
import re

import openpyxl
import pytest

from django.test import Client

from sampling.models import Individual
from tests.accounts.conftest import *
from tests.linapp.conftest import *
from tests.sampling.conftest import *
from tests.wet_storage.conftest import *

TABLES = [
    "individualstable", "extractioneventstable", "extractionstable",
    "samplingeventstable", "samplestable", "platestable",
]


def load_dojo_json(resp):
    prefix, data = resp.content.decode("utf-8").split("\n", 1)
    assert prefix == "{}&&"
    return json.loads(data)


@pytest.mark.django_db
def test_login_required(client):
    resp = client.get("/")
    assert resp.status_code == 302
    assert resp.url == "/accounts/login/"
    assert client.get("/accounts/login/").status_code == 200


def test_logout(loggedin_client):
    resp = loggedin_client.post("/accounts/logout/")
    assert resp.status_code == 200
    assert b"You have been logged out" in resp.content
    assert loggedin_client.get("/").status_code == 302


def csrf_token(resp):
    return re.search(r'csrfmiddlewaretoken" value="([^"]+)"',
                     resp.content.decode("utf-8")).group(1)


def test_csrf(user, human_cell_with_se):
    # The regular test client doesn't check the tokens.
    client = Client(enforce_csrf_checks=True)
    client.force_login(user)
    url = "/CLineage/forms/cell/add_multiple_cells"
    data = {
        "multicell-copies": 1,
        "multicell-individual": human_cell_with_se.individual_id,
        "multicell-composition": human_cell_with_se.composition_id,
    }
    n = human_cell_with_se.individual.cell_set.count()
    assert client.post(url, data).status_code == 403
    data["csrfmiddlewaretoken"] = csrf_token(client.get(url))
    assert client.post(url, data).status_code == 200
    assert human_cell_with_se.individual.cell_set.count() == n + 1
    token = csrf_token(client.get("/"))
    resp = client.post("/accounts/logout/", {"csrfmiddlewaretoken": token})
    assert resp.status_code == 200


def test_homepage(loggedin_client, human_cell_with_se):
    resp = loggedin_client.get("/")
    assert resp.status_code == 200
    page = resp.content.decode("utf-8")
    for table in TABLES:
        assert "{}Store = new dojox.data.QueryReadStore".format(table) in page
    assert loggedin_client.get("/tab:plates").status_code == 200


@pytest.mark.parametrize("table", TABLES)
def test_table_formats(loggedin_client, human_cell_with_se, table):
    data = load_dojo_json(loggedin_client.get("/", {table: "json"}))
    assert data["identifier"] == "pk"
    resp = loggedin_client.get("/", {table: "csv"})
    assert resp["Content-Disposition"] == 'attachment; filename="{}.csv"'.format(table)
    n_csv = len(list(csv.reader(io.StringIO(resp.content.decode("utf-8")))))
    resp = loggedin_client.get("/", {table: "xls"})
    sheet = openpyxl.load_workbook(io.BytesIO(resp.content)).active
    assert sheet.max_row >= n_csv


def test_table_filters(loggedin_client, human_cell_with_se):
    ind = Individual.objects.get()
    name = {"individualstable": "json", "name": ind.name[:3]}
    assert len(load_dojo_json(loggedin_client.get("/", name))["items"]) == 1
    name["name"] = "no such individual"
    assert load_dojo_json(loggedin_client.get("/", name))["items"] == []
    late = {"individualstable": "json", "born_gte": "2999-01-01T00:00:00.000Z"}
    assert load_dojo_json(loggedin_client.get("/", late))["items"] == []
    by_fk = {"samplestable": "json", "sort": "-name", "start": 0, "count": 5}
    assert len(load_dojo_json(loggedin_client.get("/", by_fk))["items"]) == 1
    combo = {"samplestable": "widget,composition"}
    assert load_dojo_json(loggedin_client.get("/", combo))["items"]


@pytest.mark.parametrize("url", [
    "individual/add", "extractionevent/add", "extraction/add",
    "samplingevent/add", "facs/add", "lasercapture/add", "cell/add",
    "cell/add_multiple_cells", "cell/add_cells_plate",
    "cell/add_cells_plate_with_names", "plate/add",
])
def test_forms(loggedin_client, human_cell_with_se, url):
    resp = loggedin_client.get("/CLineage/forms/" + url)
    assert resp.status_code == 200
    assert b"<form" in resp.content


def test_dojo_widgets(loggedin_client, human_cell_with_se):
    page = loggedin_client.get(
        "/CLineage/forms/cell/add_multiple_cells").content.decode("utf-8")
    assert 'dojoType="dijit.form.NumberTextBox"' in page
    assert 'dojoType="dijit.form.Select"' in page
    assert 'required="true"' in page


def test_multiple_cells(loggedin_client, human_cell_with_se):
    n = human_cell_with_se.individual.cell_set.count()
    resp = loggedin_client.post("/CLineage/forms/cell/add_multiple_cells", {
        "multicell-copies": 3,
        "multicell-individual": human_cell_with_se.individual_id,
        "multicell-composition": human_cell_with_se.composition_id,
        "multicell-cells_name_prefix": "new",
    })
    assert resp.status_code == 200
    assert human_cell_with_se.individual.cell_set.count() == n + 3


@pytest.mark.django_db
def test_admin(admin_client, human_cell_with_se):
    assert admin_client.get("/admin/").status_code == 200
    assert admin_client.get("/admin/sampling/cell/").status_code == 200
    url = "/admin/sampling/cell/{}/change/".format(human_cell_with_se.pk)
    assert admin_client.get(url).status_code == 200
