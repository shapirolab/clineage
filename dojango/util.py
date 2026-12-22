import json

from django.core.serializers.json import DjangoJSONEncoder
from django.http import HttpResponse


def json_encode(data):
    return json.dumps(data, cls=DjangoJSONEncoder)


def to_json_response(data):
    # The {}&& prefix is dojo's guard against JSON hijacking; dojo strips it.
    response = HttpResponse(
        "{}&&\n" + json_encode(data),
        content_type="application/json; charset=utf-8",
    )
    response["Cache-Control"] = "must-revalidate"
    return response


def to_dojo_data(items, identifier="id", num_rows=None):
    """Return the data as the dojo.data API defines."""
    ret = {"items": items}
    if identifier:
        ret["identifier"] = identifier
    if num_rows:
        ret["numRows"] = num_rows
    return ret
