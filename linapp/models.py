import os

from django.db import models
from django.contrib.auth.models import User
from django.dispatch import receiver
from django.db.models.signals import post_save
from django.urls import reverse
from django.conf import settings

from mptt.models import MPTTModel, TreeForeignKey
from utils.SequenceManipulations import *
#from sampling.models import Individual, Cell

# Create your models here.

### -------------------------------------------------------------------------------------
### Users/Roles Management
### -------------------------------------------------------------------------------------
class LineageRole(models.Model):
    name = models.CharField(max_length=50)
    read = models.BooleanField(default=True)
    write = models.BooleanField(default=False)
    delete = models.BooleanField(default=False)

    def __str__(self):
        return self.name

    @staticmethod
    def emptyRole():
        return LineageRole(name = 'Empty', read = False, write = False, delete = False)

    @staticmethod
    def emptySuperUserRole():
        return LineageRole(name = 'Empty', read = True, write = True, delete = True)
### -------------------------------------------------------------------------------------
class UserProfile(models.Model):
    user = models.OneToOneField(User, on_delete=models.CASCADE)
    institute = models.CharField(max_length=50)
    comment = models.TextField()
    def create_user_profile(sender, instance, created, **kwargs):
        if created:
            UserProfile.objects.create(user=instance)

    post_save.connect(create_user_profile, sender=User)
### -------------------------------------------------------------------------------------



class ProtocolType(models.Model):
    name = models.CharField(max_length=100)

    def __str__(self):
        return self.name
### -------------------------------------------------------------------------------------
class Protocol(models.Model):
    initials = models.CharField(max_length=10)
    name = models.CharField(max_length=100)
    abstract = models.TextField()
    fulldescription = models.TextField()
    kit = models.CharField(max_length=100, null=True, blank=True)
    type = models.ForeignKey(ProtocolType, on_delete=models.CASCADE)
    file = models.FilePathField(null=True, blank=True)

    def __str__(self):
        return self.name
### -------------------------------------------------------------------------------------

# NOTE: these are required by linapp.migrations.0001_initial
def expriment_file_path(self, filename):
    return settings.MEDIA_ROOT+'/CLineageFiles/'+self.experiment.name+'/'+filename

def sampling_event_path(self, filename):
    return settings.MEDIA_ROOT+'/CLineageFiles/sampling_events/'+self.name+'/'+filename

###----------------------------------------------------------------------------------------
### User Report Data and Tables
###----------------------------------------------------------------------------------------
class UserReport(models.Model):
    cells = models.ManyToManyField('sampling.Cell')
    partner = models.ForeignKey(User, null=True, on_delete=models.CASCADE)
    individual = models.ManyToManyField('sampling.Individual')
    creation_date = models.DateField(auto_now_add=True) #Automatically set the field to now when the object is first created.

    def __str__(self):
        return self.partner.username if self.partner else 'detached'

    @staticmethod
    def get_create_new(cells, partner=None, individual=None):
        user_report = None
        for ur in UserReport.objects.all():
            if set(ur.cells.all()) == set(cells):
                user_report = ur
        if user_report:
            print(user_report)
            if not user_report.partner and partner:
                user_report.partner = partner
                user_report.save()
            if individual and not user_report.individual.exists():
                user_report.individual.set(individual)
            return user_report
        else:
            if not cells:
                raise
            ur = UserReport.objects.create(partner=partner)
            ur.individual.set(individual or [])
            ur.cells.set(cells)
            return ur

