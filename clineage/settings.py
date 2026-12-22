# Django settings for CLineage project.
import os
import sys

DEBUG = os.environ.get('CLINEAGE_DEBUG', '') == '1'

# Comma separated host names this site is served from.
ALLOWED_HOSTS = [h for h in os.environ.get('CLINEAGE_ALLOWED_HOSTS', '').split(',') if h]

# Comma separated, e.g. https://clineage.example.org. Needed behind an HTTPS proxy.
CSRF_TRUSTED_ORIGINS = [o for o in os.environ.get('CLINEAGE_CSRF_TRUSTED_ORIGINS', '').split(',') if o]

ADMINS = (
    # ('Your Name', 'your_email@example.com'),
)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Pipeline outputs (merged reads, indices, alignments, histograms).
DATA_STORE = os.environ.get('CLINEAGE_DATA_STORE', os.path.join(BASE_DIR, 'storage'))

# <taxa>/<assembly>/chr<name>.txt, raw sequence without headers or newlines.
CHROMOSOMES_PATH = os.environ.get('CLINEAGE_CHROMOSOMES_PATH', os.path.join(BASE_DIR, 'chromosomes'))

# Folder of the old .hist outputs, read by the partner reports.
S_MAIN = os.environ.get('CLINEAGE_S_MAIN', DATA_STORE)

# Loaded from Google's CDN; set DOJANGO_DOJO_BASE_URL to use a local copy.
DOJANGO_DOJO_VERSION = "1.7.2"

# Matlab / python code of collaborators, used by some of the reconstruction and
# plotting wrappers in sequencing.phylo. Not part of this repository.
NOA_MATLAB = os.environ.get('CLINEAGE_NOA_MATLAB', '')
IGORS_CODE = os.environ.get('CLINEAGE_IGORS_CODE', '')

MANAGERS = ADMINS

# The migrations contain MySQL/MariaDB stored procedures and triggers, so this
# is the only supported backend. Django needs MariaDB 10.5 or newer.
DATABASES = {
    'default': {
        'ENGINE': 'django.db.backends.mysql',
        'NAME': os.environ.get('MYSQL_DATABASE', 'clineage'),
        'USER': os.environ.get('MYSQL_USER', 'clineage'),
        'PASSWORD': os.environ.get('MYSQL_PASSWORD', ''),
        # A path here means a unix socket.
        'HOST': os.environ.get('MYSQL_HOST', 'localhost'),
        'PORT': os.environ.get('MYSQL_PORT', '3306'),
    }
}

# Primary keys in the existing tables are plain int(11).
DEFAULT_AUTO_FIELD = 'django.db.models.AutoField'

# Local time zone for this installation. Choices can be found here:
# http://en.wikipedia.org/wiki/List_of_tz_zones_by_name
# although not all choices may be available on all operating systems.
# On Unix systems, a value of None will cause Django to use the same
# timezone as the operating system.
# If running in a Windows environment this must be set to the same as your
# system time zone.
TIME_ZONE = 'Israel'

# Language code for this installation. All choices can be found here:
# http://www.i18nguy.com/unicode/language-identifiers.html
LANGUAGE_CODE = 'en-us'

SITE_ID = 1

# If you set this to False, Django will make some optimizations so as not
# to load the internationalization machinery.
USE_I18N = True

# The database holds naive local times.
USE_TZ = False

# Absolute filesystem path to the directory that will hold user-uploaded files.
# Example: "/home/media/media.lawrence.com/media/"
MEDIA_ROOT = 'D:/CLineageFiles'
NGS_RUNS = 'S:/LINEAGE/NGS_runs'

# URL that handles the media served from MEDIA_ROOT. Make sure to use a
# trailing slash.
# Examples: "http://media.lawrence.com/media/", "http://example.com/media/"
MEDIA_URL = 'http://localhost:8000/media/'

# Absolute path to the directory static files should be collected to.
# Don't put anything in this directory yourself; store your static files
# in apps' "static/" subdirectories and in STATICFILES_DIRS.
# Example: "/home/media/media.lawrence.com/static/"
STATIC_ROOT = os.path.join(BASE_DIR, 'static')

# URL prefix for static files.
# Example: "http://media.lawrence.com/static/"
STATIC_URL = '/static/'

# Additional locations of static files
STATICFILES_DIRS = (
    # Put strings here, like "/home/html/static" or "C:/www/django/static".
    # Always use forward slashes, even on Windows.
    # Don't forget to use absolute paths, not relative paths.
)

# List of finder classes that know how to find static files in
# various locations.
STATICFILES_FINDERS = (
    'django.contrib.staticfiles.finders.FileSystemFinder',
    'django.contrib.staticfiles.finders.AppDirectoriesFinder',
#    'django.contrib.staticfiles.finders.DefaultStorageFinder',
)

# Make this unique, and don't share it with anybody.
INSECURE_SECRET_KEY = 'insecure-development-key'
SECRET_KEY = os.environ.get('CLINEAGE_SECRET_KEY', INSECURE_SECRET_KEY)

TEMPLATES = [
    {
        'BACKEND': 'django.template.backends.django.DjangoTemplates',
        'DIRS': [
            BASE_DIR + '/templates/',
            BASE_DIR + '/templates/forms',
        ],
        'OPTIONS': {
            'context_processors': [
                'django.contrib.auth.context_processors.auth',
                'django.template.context_processors.debug',
                'django.template.context_processors.i18n',
                'django.template.context_processors.media',
                'django.template.context_processors.static',
                'django.template.context_processors.tz',
                'django.contrib.messages.context_processors.messages',
                'django.template.context_processors.request',
                'django.contrib.auth.context_processors.auth',
            ],
            'debug': DEBUG,
            'loaders': [
                'django.template.loaders.filesystem.Loader',
                'django.template.loaders.app_directories.Loader',
            ],
        }
    }
]

MIDDLEWARE = (
    'whitenoise.middleware.WhiteNoiseMiddleware',  # serves the static files
    'django.middleware.common.CommonMiddleware',
    'django.contrib.sessions.middleware.SessionMiddleware',
    'django.middleware.csrf.CsrfViewMiddleware',
    'django.contrib.auth.middleware.AuthenticationMiddleware',
    'django.contrib.messages.middleware.MessageMiddleware',
    'clineage.middleware.RequireLoginMiddleware', # Use this middleware to restrict access to logged in users only.
)

LOGIN_REDIRECT_URL = '/'

ROOT_URLCONF = 'clineage.urls'

BASE_DIR = os.path.realpath(os.path.dirname(__file__) + '/..')


LOGIN_EXEMPT_URLS = [r'^soap/',
                     r'^media/',
                     r'^static/',
                     ]
LOGIN_URL = '/accounts/login/'

# ForeignKey(unique=True): turning these into OneToOneFields would rename their
# reverse accessors.
SILENCED_SYSTEM_CHECKS = ['fields.W342']

INSTALLED_APPS = (
    'django.contrib.auth',
    'django.contrib.contenttypes',
    'django.contrib.sessions',
    'django.contrib.sites',
    'django.contrib.messages',
    'django.contrib.staticfiles',
    # Uncomment the next line to enable the admin:
    'django.contrib.admin',
    # Uncomment the next line to enable admin documentation:
    # 'django.contrib.admindocs',
    'accounts',
    'linapp',
    'genomes',
    'misc',
    'lib_prep.multiplexes',
    'lib_prep.workflows',
    'primers.parts',
    'primers.synthesis',
    'sampling',
    'sequencing.analysis',
    'sequencing.runs',
    'sequencing.calling',
    'targeted_enrichment.planning',
    'targeted_enrichment.reagents',
    'targeted_enrichment.amplicons',
    'wet_storage',
    'dojango',
    'datable',
    'mptt',
    'soap',
#    'phylogeny',
    'django_extensions',
    # Migrations legacy
    #'lib_prep',
)

# A sample logging configuration. The only tangible logging
# performed by this configuration is to send an email to
# the site admins on every HTTP 500 error.
# See http://docs.djangoproject.com/en/dev/topics/logging for
# more details on how to customize your logging configuration.
LOGGING = {
    'version': 1,
    'disable_existing_loggers': False,
    'filters': {
        'require_debug_false': {
            '()': 'django.utils.log.RequireDebugFalse'
        }
    },
    'formatters': {
        'verbose': {
            'format': '%(levelname)s %(asctime)s %(module)s %(process)d %(thread)d %(message)s'
        },
        'simple': {
            'format': '%(levelname)s %(message)s'
        },
    },
    'handlers': {
        'mail_admins': {
            'level': 'ERROR',
            'filters': ['require_debug_false'],
            'class': 'django.utils.log.AdminEmailHandler'
        },
        'console': {
            'level': 'DEBUG',
            'class': 'logging.StreamHandler',
            'formatter': 'simple'
        },
    },
    'loggers': {
        'django.request': {
            'handlers': ['mail_admins', 'console'],
            'level': 'INFO',
            'propagate': True,
        },
        'root': {
            'handlers': ['console'],
            'level': 'INFO',
        }
    }
}


try:
    from .local_settings import *
except ImportError:
    pass

