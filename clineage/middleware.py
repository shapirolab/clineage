import re

from django.conf import settings
from django.http import HttpResponseRedirect


class RequireLoginMiddleware:
    """
    Middleware that requires a user to be authenticated to view any page other
    than LOGIN_URL. Exemptions to this requirement can optionally be specified
    in settings via a list of regular expressions in LOGIN_EXEMPT_URLS (which
    you can copy from your urls.py).

    Must come after AuthenticationMiddleware.
    """

    def __init__(self, get_response):
        self.get_response = get_response
        self.exempt_urls = [
            re.compile(re.escape(settings.LOGIN_URL.lstrip('/')))
        ] + [re.compile(e) for e in getattr(settings, 'LOGIN_EXEMPT_URLS', [])]

    def __call__(self, request):
        if not request.user.is_authenticated:
            path = request.path_info.lstrip('/')
            if not any(m.match(path) for m in self.exempt_urls):
                return HttpResponseRedirect(settings.LOGIN_URL)
        return self.get_response(request)
