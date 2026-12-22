
from django.urls import re_path

from sequencing.analysis import views

urlpatterns = [
    re_path(r'^(?P<ngs_run>[a-zA-Z0-9-_]+)/summary.xlsx$', views.summary_table),
]
