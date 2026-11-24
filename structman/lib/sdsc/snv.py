from structman.lib.sdsc.sdsc_utils import doomsday_protocol
from structman.base_utils.base_utils import Slotted_obj


def merge_input_tags(input_tags: dict[str, set[str]] | None, other_input_tags: dict[str, set[str]] | None) -> dict[str, set[str]] | None:
    """The union of two input id -> tags maps, per input id."""
    if other_input_tags is None:
        return input_tags
    if input_tags is None:
        input_tags = {}
    for input_id, tags in other_input_tags.items():
        input_tags[input_id] = input_tags.get(input_id, set()) | tags
    return input_tags


class SNV(Slotted_obj):
    __slots__ = ['new_aa', 'database_id', 'stored', 'tags', 'input_tags']

    def __init__(self, new_aa = None, tags=set(), database_id=None, input_tags=None):
        self.new_aa = new_aa
        self.tags = tags.copy()
        self.database_id = database_id
        self.stored = (database_id is not None)
        # The tags per input entry, once proteins of identical sequence got fused
        # (Protein.stamp_input_tags). tags is then the union of all entries' tags, which mixes
        # their measurements. None for an SNV that was never fused: its tags all belong to the
        # input entry of its protein.
        self.input_tags = merge_input_tags(None, input_tags)

    def fuse(self, other_snv):
        self.tags = self.tags | other_snv.tags
        self.input_tags = merge_input_tags(self.input_tags, other_snv.input_tags)
        other_snv.deconstruct()
        del other_snv

    def copy(self):
        copy_snv = SNV(self.new_aa, database_id = self.database_id, tags = self.tags, input_tags = self.input_tags)
        return copy_snv

    def deconstruct(self):
        doomsday_protocol(self)
