from django import template

from dojango.config import get_context_dict

register = template.Library()


@register.simple_tag(takes_context=True)
def set_dojango_context(context):
    """Make the dojo URLs available to the template as DOJANGO."""
    context["DOJANGO"] = get_context_dict()
    return ""
