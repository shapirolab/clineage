from django.template import Library
from django.utils.safestring import mark_safe

from dojango.util import json_encode

register = Library()


@register.filter
def json(value):
    return mark_safe(json_encode(value).replace("<", "\\u003c"))
