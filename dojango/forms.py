"""
Django form fields rendered as dijit widgets. Validation attributes of the
field (required, max_length, ...) are passed on to the widget.
"""
from django import forms

from dojango.util import json_encode

__all__ = (
    "CharField", "IntegerField", "DateField", "ModelChoiceField", "Textarea",
)


class DojoWidgetMixin:
    dojo_type = None

    def get_context(self, name, value, attrs):
        context = super().get_context(name, value, attrs)
        widget_attrs = context["widget"]["attrs"]
        widget_attrs["dojoType"] = self.dojo_type
        # dijit expects true/false, not a bare HTML attribute
        for key, val in widget_attrs.items():
            if isinstance(val, bool):
                widget_attrs[key] = json_encode(val)
        return context


class ValidationTextInput(DojoWidgetMixin, forms.TextInput):
    dojo_type = "dijit.form.ValidationTextBox"


class NumberTextInput(DojoWidgetMixin, forms.TextInput):
    dojo_type = "dijit.form.NumberTextBox"


class DateInput(DojoWidgetMixin, forms.DateInput):
    dojo_type = "dijit.form.DateTextBox"

    def __init__(self, attrs=None):
        # dojo does the locale specific formatting
        super().__init__(attrs, format="%Y-%m-%d")


class Select(DojoWidgetMixin, forms.Select):
    dojo_type = "dijit.form.Select"


class Textarea(DojoWidgetMixin, forms.Textarea):
    dojo_type = "dijit.form.Textarea"


class DojoFieldMixin:
    def widget_attrs(self, widget):
        attrs = super().widget_attrs(widget)
        if isinstance(widget, DojoWidgetMixin):
            if not isinstance(widget, Textarea):
                attrs["required"] = bool(self.required)
            if self.help_text and not isinstance(widget, (Textarea, Select)):
                attrs["promptMessage"] = str(self.help_text)
        return attrs


class CharField(DojoFieldMixin, forms.CharField):
    widget = ValidationTextInput


class IntegerField(DojoFieldMixin, forms.IntegerField):
    widget = NumberTextInput


class DateField(DojoFieldMixin, forms.DateField):
    widget = DateInput


class ModelChoiceField(DojoFieldMixin, forms.ModelChoiceField):
    widget = Select
