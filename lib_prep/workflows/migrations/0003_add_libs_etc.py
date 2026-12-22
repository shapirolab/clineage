# -*- coding: utf-8 -*-


from django.db import migrations, models
import django

from utils.content_type_operation import AlterContentType


class Migration(migrations.Migration):

    dependencies = [
        ('sampling', '0001_initial'),
        ('parts', '0003_add_padlock_parts'),
        ('multiplexes', '0002_pcr1panel'),
        ('workflows', '0002_subclass_cell_content_protocol'),
    ]

    operations = [
        migrations.RenameModel(
            old_name='CellContent',
            new_name='AmplifiedContent',
        ),
        AlterContentType(
            from_model='cellcontent',
            to_app='workflows',
            to_model='amplifiedcontent',
        ),
        migrations.RemoveField(
            model_name='AmplifiedContent',
            name='type',
        ),
        migrations.RemoveField(
            model_name='AmplifiedContent',
            name='user',
        ),
        migrations.CreateModel(
            name='BarcodedContent',
            fields=[
                ('id', models.AutoField(verbose_name='ID', serialize=False, auto_created=True, primary_key=True)),
            ],
        ),
        migrations.CreateModel(
            name='BarcodePair',
            fields=[
                ('id', models.AutoField(verbose_name='ID', serialize=False, auto_created=True, primary_key=True)),
                ('left', models.ForeignKey(to='parts.DNABarcode1', on_delete=models.CASCADE)),
                ('right', models.ForeignKey(to='parts.DNABarcode2', on_delete=models.CASCADE)),
            ],
        ),
        migrations.CreateModel(
            name='Library',
            fields=[
                ('id', models.AutoField(verbose_name='ID', serialize=False, auto_created=True, primary_key=True)),
                ('name', models.CharField(max_length=50)),
            ],
        ),
        migrations.CreateModel(
            name='MagicalPCR1BarcodedContent',
            fields=[
                ('barcodedcontent_ptr', models.OneToOneField(parent_link=True, auto_created=True, primary_key=True, serialize=False, to='workflows.BarcodedContent', on_delete=models.CASCADE)),
                ('content', models.ForeignKey(to='workflows.AmplifiedContent', on_delete=models.CASCADE)),
            ],
            bases=('workflows.barcodedcontent',),
        ),
        migrations.CreateModel(
            name='MagicalPCR1Library',
            fields=[
                ('library_ptr', models.OneToOneField(parent_link=True, auto_created=True, primary_key=True, serialize=False, to='workflows.Library', on_delete=models.CASCADE)),
                ('panel', models.ForeignKey(on_delete=django.db.models.deletion.CASCADE, to='multiplexes.PCR1Panel')),
            ],
            bases=('workflows.library',),
        ),
        migrations.DeleteModel(
            name='CellContentType',
        ),
        migrations.AddField(
            model_name='barcodedcontent',
            name='barcodes',
            field=models.ForeignKey(to='workflows.BarcodePair', on_delete=models.CASCADE),
        ),
        migrations.AddField(
            model_name='magicalpcr1barcodedcontent',
            name='library',
            field=models.ForeignKey(to='workflows.MagicalPCR1Library', on_delete=models.CASCADE),
        ),
    ]
