from django.contrib import admin
from django.urls import include, path, re_path
from django.views.generic import TemplateView

from linapp.views import homepage

urlpatterns = [
    path('CLineage/', include('linapp.urls')),

    # Homepage
    path('', homepage, name='homepage'),
    re_path(r'^tab:(?P<tab>\w+)$', homepage, name='homepage_tab'),

    # Login/Logout/Register Account
    path('accounts/', include('accounts.urls')),

    path('admin/', admin.site.urls),

    # TriStateCheckbox tests
    path('success_page_background/', TemplateView.as_view(template_name='success_page_background.html')),

    path('soap/', include('soap.urls')),

    # Runs analysis
    path('analysis/', include('sequencing.analysis.urls')),
]
