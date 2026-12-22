
from django.contrib.contenttypes import fields
from django.db import models

from model_utils.managers import InheritanceManager

from primers.synthesis.models import PCR1PlusPrimer, PCR1MinusPrimer, \
    PCR1WithCompanyTagPlusPrimer, PCR1WithCompanyTagMinusPrimer, \
    TargetedNoTailPlusPrimer, TargetedNoTailMinusPrimer, OM6Padlock, \
    OM6PadlockDeprecated
from targeted_enrichment.planning.models import TargetEnrichment
from targeted_enrichment.amplicons.models import PlainTargetedAmplicon, \
    UMITargetedAmplicon, TargetedAmpliconWithCompanyTag
from wet_storage.models import SampleLocation


class TargetEnrichmentFailureType(models.Model):
    """
    1 = No product
    2 = Primer dimer is wider, equal or  close to the same band width of expected product
    3 = Smear or more than 3 products  (other than the primer dimer which can be purified). If less than 3, real product
        has to be wider than byproducts.
    4 = More than 1 product is in the range of correct size.
    5 = NGS failure - Primer pair did not work in the context of a successful NGS run (amplified and sequenced).
    """
    name = models.CharField(max_length=50)
    description = models.TextField(null=True, blank=True)

    def __str__(self):
        return self.name


class TargetedEnrichmentReagent(models.Model):
    te = models.ForeignKey(TargetEnrichment, on_delete=models.CASCADE)  # TODO: maybe kill?
    passed_validation = models.BooleanField(null=True)
    validation_failure = models.ForeignKey(TargetEnrichmentFailureType, null=True, on_delete=models.CASCADE)
    validation_date = models.DateField(null=True, blank=True)
    comment = models.CharField(max_length=50, blank=True, null=True)
    physical_locations = fields.GenericRelation(SampleLocation,
                                                 content_type_field='content_type',
                                                 object_id_field='object_id')
    old_adam_te_pk = models.PositiveIntegerField(null=True)

    objects = InheritanceManager()

    class Meta:
        abstract = True


class TwoPrimersStrMixin(object):
    def __str__(self):
        return "{}, {}".format(self.left_primer, self.right_primer)


class PCR1PrimerPairTERBase(TwoPrimersStrMixin, TargetedEnrichmentReagent):
    pass


class PCR1PrimerPairTER(PCR1PrimerPairTERBase):
    amplicon = models.ForeignKey(PlainTargetedAmplicon, on_delete=models.CASCADE)
    left_primer = models.ForeignKey(PCR1PlusPrimer, on_delete=models.CASCADE)
    right_primer = models.ForeignKey(PCR1MinusPrimer, on_delete=models.CASCADE)


class PCR1WithCompanyTagPrimerPairTER(PCR1PrimerPairTERBase):
    amplicon = models.ForeignKey(TargetedAmpliconWithCompanyTag, on_delete=models.CASCADE)
    left_primer = models.ForeignKey(PCR1WithCompanyTagPlusPrimer, on_delete=models.CASCADE)
    right_primer = models.ForeignKey(PCR1WithCompanyTagMinusPrimer, on_delete=models.CASCADE)


class PCR1PrimerPairTERDeprecated(PCR1PrimerPairTERBase): #TODO: kill?
    amplicon = models.ForeignKey(PlainTargetedAmplicon, on_delete=models.CASCADE)
    left_primer = models.ForeignKey(PCR1PlusPrimer, on_delete=models.CASCADE)
    right_primer = models.ForeignKey(PCR1MinusPrimer, on_delete=models.CASCADE)


class TargetedNoTailPrimerPairTER(TwoPrimersStrMixin, TargetedEnrichmentReagent):
    amplicon = models.ForeignKey(PlainTargetedAmplicon, on_delete=models.CASCADE)
    left_primer = models.ForeignKey(TargetedNoTailPlusPrimer, on_delete=models.CASCADE)
    right_primer = models.ForeignKey(TargetedNoTailMinusPrimer, on_delete=models.CASCADE)


class OM6PadlockTERBase(TargetedEnrichmentReagent):
    amplicon = models.ForeignKey(UMITargetedAmplicon, on_delete=models.CASCADE)

    def __str__(self):
        return "{}".format(self.padlock)


class OM6PadlockTER(OM6PadlockTERBase):
    padlock = models.ForeignKey(OM6Padlock, on_delete=models.CASCADE)


class OM6PadlockTERDeprecated(OM6PadlockTERBase):
    padlock = models.ForeignKey(OM6PadlockDeprecated, on_delete=models.CASCADE)
