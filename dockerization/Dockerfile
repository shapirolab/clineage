# Build from the repository root:
#   docker build -t clineage -f dockerization/Dockerfile .
FROM condaforge/miniforge3:26.9.4-2

COPY environment.yml /tmp/environment.yml
RUN mamba env create -f /tmp/environment.yml && mamba clean -afy
ENV PATH=/opt/conda/envs/clineage/bin:$PATH \
    PYTHONPATH=/clineage \
    DJANGO_SETTINGS_MODULE=clineage.settings

COPY . /clineage
WORKDIR /clineage
RUN python manage.py collectstatic --noinput

EXPOSE 8000
CMD ["gunicorn", "--bind", "0.0.0.0:8000", "--workers", "4", "--timeout", "600", "clineage.wsgi"]
