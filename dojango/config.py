"""Where the dojo toolkit is loaded from; exposed to templates as DOJANGO."""
from django.conf import settings


def get_context_dict():
    version = getattr(settings, "DOJANGO_DOJO_VERSION", "1.7.2")
    base = getattr(
        settings,
        "DOJANGO_DOJO_BASE_URL",
        "https://ajax.googleapis.com/ajax/libs/dojo/{}".format(version),
    )
    theme = getattr(settings, "DOJANGO_DOJO_THEME", "claro")
    return {
        "VERSION": version,
        "THEME": theme,
        "THEME_CSS_URL": "{0}/dijit/themes/{1}/{1}.css".format(base, theme),
        "DOJO_URL": base + "/dojo",
        "DIJIT_URL": base + "/dijit",
        "DOJOX_URL": base + "/dojox",
        "DOJO_SRC_FILE": base + "/dojo/dojo.js",
        "DEBUG": settings.DEBUG,
    }
