import lxml.etree as ET
import numpy as np

import openmc
import openmc.checkvalue as cv
from .mixin import EqualityMixin, IDManagerMixin
from ._xml import get_text


class Sensitivity(EqualityMixin, IDManagerMixin):
    """A perturbed cross section (or resonance parameter set).

    A sensitivity describes only what is perturbed. To tally the sensitivity of
    a response, list it on a :class:`openmc.SensitivityFilter` and add that
    filter to an ordinary tally.

    Parameters
    ----------
    sensitivity_id : int, optional
        Unique identifier. If none is specified, one is assigned automatically
    variable : {'cross_section', 'multipole', 'curve_fit'}
        What is perturbed
    nuclide : str
        The perturbed nuclide, e.g., 'Fe56'. For photon data, this is the
        nuclide's share of its element.
    reaction : str
        The perturbed reaction, e.g., 'total', '(n,p)' or 'incoherent'
    energy : iterable of float or openmc.EnergyFilter
        Energy grid in [eV] on which the perturbation is resolved. An energy
        filter is written once and shared by every sensitivity that uses it. It
        only supplies the grid and does not bin any score.
    particle : {'neutron', 'photon'}
        Whether neutron or photon data is perturbed

    """

    next_id = 1
    used_ids = set()

    def __init__(self, sensitivity_id=None, variable='cross_section',
                 nuclide=None, reaction=None, energy=None, particle='neutron'):
        self.id = sensitivity_id
        self.variable = variable
        self.nuclide = nuclide
        self.reaction = reaction
        self.energy = energy
        self.particle = particle

    def __repr__(self):
        string = 'Sensitivity\n'
        string += '{: <16}=\t{}\n'.format('\tID', self.id)
        string += '{: <16}=\t{}\n'.format('\tVariable', self.variable)
        string += '{: <16}=\t{}\n'.format('\tParticle', self.particle)
        string += '{: <16}=\t{}\n'.format('\tNuclide', self.nuclide)
        if self.variable == 'cross_section':
            string += '{: <16}=\t{}\n'.format('\tReaction', self.reaction)
            string += '{: <16}=\t{}\n'.format('\tEnergy', self.energy)
        return string

    @property
    def variable(self):
        return self._variable

    @variable.setter
    def variable(self, var):
        if var is not None:
            cv.check_value('sensitivity variable', var,
                           ('cross_section', 'multipole', 'curve_fit'))
        self._variable = var

    @property
    def nuclide(self):
        return self._nuclide

    @nuclide.setter
    def nuclide(self, nuc):
        if nuc is not None:
            cv.check_type('sensitivity nuclide', nuc, str)
        self._nuclide = nuc

    @property
    def reaction(self):
        return self._reaction

    @reaction.setter
    def reaction(self, rxn):
        if rxn is not None:
            cv.check_type('sensitivity reaction', rxn, str)
        self._reaction = rxn

    @property
    def particle(self):
        return self._particle

    @particle.setter
    def particle(self, particle):
        cv.check_value('sensitivity particle', particle, ('neutron', 'photon'))
        self._particle = particle

    @property
    def energy(self):
        """Energy grid in [eV]"""
        if self.energy_filter is not None:
            return self.energy_filter.values
        return self._energy

    @energy.setter
    def energy(self, energy):
        self.energy_filter = None
        self._energy = None
        if isinstance(energy, openmc.EnergyFilter):
            self.energy_filter = energy
        elif energy is not None:
            self._energy = np.asarray(energy, dtype=float)

    def to_xml_element(self):
        """Return XML representation of the sensitivity"""
        element = ET.Element("sensitivity")
        element.set("id", str(self.id))
        element.set("variable", self.variable)
        element.set("particle", self.particle)
        element.set("nuclide", self.nuclide)
        if self.variable == 'cross_section':
            element.set("reaction", self.reaction)
            if self.energy_filter is not None:
                element.set("energy_filter", str(self.energy_filter.id))
            else:
                subelement = ET.SubElement(element, 'energy')
                subelement.text = ' '.join(str(e) for e in self.energy)
        return element

    @classmethod
    def from_xml_element(cls, elem, filters=None):
        variable = elem.get("variable")
        energy = reaction = None
        if variable == 'cross_section':
            reaction = elem.get("reaction")
            if elem.get("energy_filter") is not None:
                energy = filters[int(elem.get("energy_filter"))]
            else:
                energy = [float(x) for x in get_text(elem, 'energy').split()]
        return cls(int(elem.get("id")), variable, elem.get("nuclide"), reaction,
                   energy, elem.get("particle", "neutron"))


def relative_sensitivity(tally, nominal):
    """Divide a sensitivity tally by its nominal response.

    Parameters
    ----------
    tally : openmc.Tally
        Tally with a :class:`openmc.SensitivityFilter`
    nominal : openmc.Tally
        The same tally without the sensitivity filter

    Returns
    -------
    mean, std_dev : numpy.ndarray
        Relative sensitivities in [%/%] with one axis per filter (in the order
        they are on ``tally``), then nuclides, then scores. The standard
        deviation treats the two tallies as independent.

    """
    axis = [isinstance(f, openmc.SensitivityFilter)
            for f in tally.filters].index(True)
    others = [f for i, f in enumerate(tally.filters) if i != axis]
    if others != list(nominal.filters) or tally.scores != nominal.scores \
            or tally.nuclides != nominal.nuclides:
        raise ValueError('The nominal tally must have the same filters (without '
                         'the sensitivity filter), nuclides and scores.')

    def get(t, value):
        shape = [f.num_bins for f in t.filters]
        shape += [t.num_nuclides, t.num_scores]
        return t.get_reshaped_data(value).reshape(shape)

    s, ds = get(tally, 'mean'), get(tally, 'std_dev')
    r = np.expand_dims(get(nominal, 'mean'), axis)
    dr = np.expand_dims(get(nominal, 'std_dev'), axis)
    with np.errstate(divide='ignore', invalid='ignore'):
        mean = np.where(r != 0, s / r, 0.0)
        std_dev = np.where(r != 0, np.hypot(ds, mean * dr) / np.abs(r), 0.0)
    return mean, std_dev
