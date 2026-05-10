#include "box/branching_scheme_maximal_spaces.hpp"

#include "packingsolver/box/solution.hpp"

using namespace packingsolver;
using namespace packingsolver::box;

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////// Internals ///////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

namespace
{

struct AnchorInfo
{
    Length distance;
    bool dir_x;
    bool dir_y;
    bool dir_z;
    Volume space_volume;
};

/**
 * For each axis, compute the distance from the space to the nearest bin wall
 * (min of distance to the low wall and distance to the high wall), and record
 * which wall is closer (dir = true means the high wall is closer, so the block
 * should be placed against the high end of the space).  The total anchor
 * distance is the sum of the three per-axis minima; the anchor corner is the
 * corner of the space nearest to a bin corner.
 */
AnchorInfo compute_anchor_info(const EmptySpace& space, const Box& bin_box)
{
    Length dist_x_start = space.bl_corner.x;
    Length dist_x_end = bin_box.x - space.xe();
    Length dist_y_start = space.bl_corner.y;
    Length dist_y_end = bin_box.y - space.ye();
    Length dist_z_start = space.bl_corner.z;
    Length dist_z_end = bin_box.z - space.ze();
    AnchorInfo info;
    info.dir_x = dist_x_end < dist_x_start;
    info.dir_y = dist_y_end < dist_y_start;
    info.dir_z = dist_z_end < dist_z_start;
    info.distance = std::min(dist_x_start, dist_x_end)
        + std::min(dist_y_start, dist_y_end)
        + std::min(dist_z_start, dist_z_end);
    info.space_volume = space.box.volume();
    return info;
}

Point compute_block_position(
        const AnchorInfo& anchor,
        const EmptySpace& space,
        const Box& block_box)
{
    Point pos;
    pos.x = anchor.dir_x? space.xe() - block_box.x: space.xs();
    pos.y = anchor.dir_y? space.ye() - block_box.y: space.ys();
    pos.z = anchor.dir_z? space.ze() - block_box.z: space.zs();
    return pos;
}

} // anonymous namespace

////////////////////////////////////////////////////////////////////////////////
///////////////////////////// BranchingSchemeMaximalSpaces ////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

BranchingSchemeMaximalSpaces::BranchingSchemeMaximalSpaces(
        const Instance& instance,
        const std::vector<std::vector<Block>>& blocks,
        const Parameters& parameters):
    instance_(instance),
    blocks_(blocks),
    parameters_(parameters)
{
}

const std::shared_ptr<BranchingSchemeMaximalSpaces::Node> BranchingSchemeMaximalSpaces::root() const
{
    auto node = std::make_shared<Node>();
    node->id = node_id_++;
    node->item_number_of_copies.assign(instance_.number_of_item_types(), 0);
    node->number_of_bins = 0;
    return node;
}

const std::vector<BranchingSchemeMaximalSpaces::Insertion>& BranchingSchemeMaximalSpaces::insertions(
        const std::shared_ptr<Node>& parent) const
{
    insertions_.clear();

    // Try spaces in anchor-distance order (K3) until one yields a feasible
    // insertion (K4).  Spaces that cannot fit any remaining block are skipped:
    // item counts only increase as we go deeper, so a space that cannot fit
    // anything now can never fit anything later.
    if (!parent->empty_spaces.empty()) {
        BinPos bin_pos = parent->number_of_bins - 1;
        BinTypeId bin_type_id = instance_.bin_type_id(bin_pos);
        const BinType& bin_type = instance_.bin_type(bin_type_id);

        // Find the best space that can fit at least one block (K3).
        // Spaces that fit no block are skipped permanently: item counts only
        // increase deeper, so they will never become useful.
        ItemPos best_space_idx = -1;
        AnchorInfo best_anchor;
        for (ItemPos space_idx = 0;
                space_idx < (ItemPos)parent->empty_spaces.size();
                ++space_idx) {
            const EmptySpace& space = parent->empty_spaces[space_idx];
            bool has_fitting_block = false;
            for (ItemPos block_id = 0; block_id < (ItemPos)blocks_[bin_type_id].size(); ++block_id) {
                const Block& block = blocks_[bin_type_id][block_id];
                if (block.box.x > space.box.x
                        || block.box.y > space.box.y
                        || block.box.z > space.box.z)
                    continue;
                bool feasible = true;
                for (const auto& item_copy: block.item_copies) {
                    if (parent->item_number_of_copies[item_copy.first] + item_copy.second
                            > instance_.item_type(item_copy.first).copies) {
                        feasible = false;
                        break;
                    }
                }
                if (feasible) {
                    has_fitting_block = true;
                    break;
                }
            }
            if (!has_fitting_block)
                continue;
            AnchorInfo anchor = compute_anchor_info(space, bin_type.box);
            if (best_space_idx == -1
                    || anchor.distance < best_anchor.distance
                    || (anchor.distance == best_anchor.distance
                        && anchor.space_volume > best_anchor.space_volume)) {
                best_space_idx = space_idx;
                best_anchor = anchor;
            }
        }

        // Generate one insertion per fitting block in the best space (K4).
        if (best_space_idx != -1) {
            const EmptySpace& space = parent->empty_spaces[best_space_idx];
            for (ItemPos block_id = 0; block_id < (ItemPos)blocks_[bin_type_id].size(); ++block_id) {
                const Block& block = blocks_[bin_type_id][block_id];
                if (block.box.x > space.box.x
                        || block.box.y > space.box.y
                        || block.box.z > space.box.z)
                    continue;
                bool feasible = true;
                for (const auto& item_copy: block.item_copies) {
                    if (parent->item_number_of_copies[item_copy.first] + item_copy.second
                            > instance_.item_type(item_copy.first).copies) {
                        feasible = false;
                        break;
                    }
                }
                if (!feasible)
                    continue;
                Insertion insertion;
                insertion.new_bin = false;
                insertion.block_id = block_id;
                insertion.bl_corner = compute_block_position(best_anchor, space, block.box);
                insertions_.push_back(insertion);
            }
        }
    }

    // Insert in a new bin.
    if (insertions_.empty()
            && parent->number_of_bins < instance_.number_of_bins()) {
        BinPos bin_pos = parent->number_of_bins;
        BinTypeId bin_type_id = instance().bin_type_id(bin_pos);
        const BinType& bin_type = instance().bin_type(bin_type_id);
        EmptySpace new_bin_space;
        new_bin_space.bl_corner.x = 0;
        new_bin_space.bl_corner.y = 0;
        new_bin_space.bl_corner.z = 0;
        new_bin_space.box = bin_type.box;
        AnchorInfo anchor = compute_anchor_info(new_bin_space, bin_type.box);
        for (ItemPos block_id = 0; block_id < (ItemPos)blocks_[bin_type_id].size(); ++block_id) {
            const Block& block = blocks_[bin_type_id][block_id];
            if (block.box.x > bin_type.box.x
                    || block.box.y > bin_type.box.y
                    || block.box.z > bin_type.box.z)
                continue;
            bool feasible = true;
            for (const auto& item_copy: block.item_copies) {
                if (parent->item_number_of_copies[item_copy.first] + item_copy.second
                        > instance_.item_type(item_copy.first).copies) {
                    feasible = false;
                    break;
                }
            }
            if (!feasible)
                continue;
            Insertion insertion;
            insertion.new_bin = true;
            insertion.block_id = block_id;
            insertion.bl_corner = compute_block_position(anchor, new_bin_space, block.box);
            insertions_.push_back(insertion);
        }
    }
    return insertions_;
}

BranchingSchemeMaximalSpaces::Node BranchingSchemeMaximalSpaces::child_tmp(
        const std::shared_ptr<Node>& parent,
        const Insertion& insertion) const
{
    Node node;
    node.id = node_id_++;
    node.parent = parent;
    node.block_id = insertion.block_id;
    node.bl_corner = insertion.bl_corner;
    node.new_bin = insertion.new_bin;
    node.item_number_of_copies = parent->item_number_of_copies;
    node.allocated_volume = parent->allocated_volume;
    node.number_of_items = parent->number_of_items;
    node.number_of_bins = parent->number_of_bins;
    node.profit = parent->profit;

    if (insertion.new_bin) {
        node.number_of_bins++;
        node.empty_spaces.clear();
        BinTypeId new_bin_type_id = instance_.bin_type_id(node.number_of_bins - 1);
        EmptySpace new_bin_space;
        new_bin_space.bl_corner.x = 0;
        new_bin_space.bl_corner.y = 0;
        new_bin_space.bl_corner.z = 0;
        new_bin_space.box = instance_.bin_type(new_bin_type_id).box;
        node.empty_spaces.push_back(new_bin_space);
    } else {
        node.empty_spaces = parent->empty_spaces;
    }

    BinPos bin_pos = node.number_of_bins - 1;
    BinTypeId bin_type_id = instance_.bin_type_id(bin_pos);
    const Block& block = blocks_[bin_type_id][insertion.block_id];
    for (const auto& item_copy: block.item_copies) {
        node.item_number_of_copies[item_copy.first] += item_copy.second;
        node.profit += instance_.item_type(item_copy.first).profit * item_copy.second;
    }
    node.allocated_volume += block.allocated_volume;
    node.number_of_items += (ItemPos)block.items.size();

    cut_spaces(node.empty_spaces, insertion.bl_corner, block.box);

    return node;
}

bool BranchingSchemeMaximalSpaces::better(
        const std::shared_ptr<Node>& node_1,
        const std::shared_ptr<Node>& node_2) const
{
    switch (instance().objective()) {
    case Objective::BinPacking: case Objective::VariableSizedBinPacking: {
        if (!leaf(node_1))
            return false;
        if (!leaf(node_2))
            return true;
        return node_2->number_of_bins > node_1->number_of_bins;
    } case Objective::Knapsack: {
        return node_2->profit < node_1->profit;
    } case Objective::Feasibility: {
        return node_2->profit < node_1->profit;
    } default: {
        std::stringstream ss;
        ss << FUNC_SIGNATURE << ": "
            << "Branching scheme 'box::BranchingScheme' "
            << "does not support objective '" << instance().objective() << "'.";
        throw std::logic_error(ss.str());
        return false;
    }
    }
}

bool BranchingSchemeMaximalSpaces::bound(
        const std::shared_ptr<Node>& node_1,
        const std::shared_ptr<Node>& node_2) const
{
    return false;
}

Solution BranchingSchemeMaximalSpaces::to_solution(const std::shared_ptr<Node>& node) const
{
    Solution solution(instance_);
    if (node->number_of_bins == 0)
        return solution;

    BinPos bin_pos = -1;
    BinPos bin_count = 0;

    std::vector<const Node*> path;
    for (const Node* current = node.get();
            current->parent != nullptr;
            current = current->parent.get())
        path.push_back(current);
    std::reverse(path.begin(), path.end());

    for (const Node* current: path) {
        if (current->new_bin) {
            BinTypeId bin_type_id = instance_.bin_type_id(bin_count);
            bin_pos = solution.add_bin(bin_type_id, 1);
            bin_count++;
        }
        BinTypeId bin_type_id = instance_.bin_type_id(bin_count - 1);
        const Block& block = blocks_[bin_type_id][current->block_id];
        for (const SolutionItem& solution_item: block.items) {
            Point item_bl_corner;
            item_bl_corner.x = current->bl_corner.x + solution_item.bl_corner.x;
            item_bl_corner.y = current->bl_corner.y + solution_item.bl_corner.y;
            item_bl_corner.z = current->bl_corner.z + solution_item.bl_corner.z;
            solution.add_item(
                bin_pos,
                solution_item.item_type_id,
                item_bl_corner,
                solution_item.rotation);
        }
    }

    return solution;
}

////////////////////////////////////////////////////////////////////////////////
//////////////////////////////// Static helpers /////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

bool BranchingSchemeMaximalSpaces::overlaps(
        const EmptySpace& space,
        Point bl_corner,
        const Box& block_box)
{
    return bl_corner.x < space.xe() && bl_corner.x + block_box.x > space.xs()
        && bl_corner.y < space.ye() && bl_corner.y + block_box.y > space.ys()
        && bl_corner.z < space.ze() && bl_corner.z + block_box.z > space.zs();
}

void BranchingSchemeMaximalSpaces::add_empty_space(
        std::vector<EmptySpace>& spaces,
        const EmptySpace& new_space)
{
    if (new_space.box.x == 0 || new_space.box.y == 0 || new_space.box.z == 0)
        return;
    for (const EmptySpace& existing: spaces)
        if (existing.contains(new_space))
            return;
    spaces.push_back(new_space);
}

void BranchingSchemeMaximalSpaces::cut_spaces(
        std::vector<EmptySpace>& spaces,
        Point bl_corner,
        const Box& block_box)
{
    for (ItemPos i = 0; i < (ItemPos)spaces.size(); ) {
        if (!overlaps(spaces[i], bl_corner, block_box)) {
            ++i;
            continue;
        }
        // Copy the overlapping space, then remove it with O(1) swap.
        EmptySpace space = spaces[i];
        spaces[i] = spaces.back();
        spaces.pop_back();

        // Generate up to 6 maximal sub-spaces (one per face of the block).
        // Each sub-space spans the full extent of the parent space in the two
        // dimensions perpendicular to the cut direction.

        // Back (x-)
        if (bl_corner.x > space.xs()) {
            EmptySpace sub;
            sub.bl_corner.x = space.bl_corner.x;
            sub.bl_corner.y = space.bl_corner.y;
            sub.bl_corner.z = space.bl_corner.z;
            sub.box.x = bl_corner.x - space.bl_corner.x;
            sub.box.y = space.box.y;
            sub.box.z = space.box.z;
            add_empty_space(spaces, sub);
        }
        // Front (x+)
        if (bl_corner.x + block_box.x < space.xe()) {
            EmptySpace sub;
            sub.bl_corner.x = bl_corner.x + block_box.x;
            sub.bl_corner.y = space.bl_corner.y;
            sub.bl_corner.z = space.bl_corner.z;
            sub.box.x = space.xe() - (bl_corner.x + block_box.x);
            sub.box.y = space.box.y;
            sub.box.z = space.box.z;
            add_empty_space(spaces, sub);
        }
        // Right (y-)
        if (bl_corner.y > space.ys()) {
            EmptySpace sub;
            sub.bl_corner.x = space.bl_corner.x;
            sub.bl_corner.y = space.bl_corner.y;
            sub.bl_corner.z = space.bl_corner.z;
            sub.box.x = space.box.x;
            sub.box.y = bl_corner.y - space.bl_corner.y;
            sub.box.z = space.box.z;
            add_empty_space(spaces, sub);
        }
        // Left (y+)
        if (bl_corner.y + block_box.y < space.ye()) {
            EmptySpace sub;
            sub.bl_corner.x = space.bl_corner.x;
            sub.bl_corner.y = bl_corner.y + block_box.y;
            sub.bl_corner.z = space.bl_corner.z;
            sub.box.x = space.box.x;
            sub.box.y = space.ye() - (bl_corner.y + block_box.y);
            sub.box.z = space.box.z;
            add_empty_space(spaces, sub);
        }
        // Bottom (z-)
        if (bl_corner.z > space.zs()) {
            EmptySpace sub;
            sub.bl_corner.x = space.bl_corner.x;
            sub.bl_corner.y = space.bl_corner.y;
            sub.bl_corner.z = space.bl_corner.z;
            sub.box.x = space.box.x;
            sub.box.y = space.box.y;
            sub.box.z = bl_corner.z - space.bl_corner.z;
            add_empty_space(spaces, sub);
        }
        // Top (z+)
        if (bl_corner.z + block_box.z < space.ze()) {
            EmptySpace sub;
            sub.bl_corner.x = space.bl_corner.x;
            sub.bl_corner.y = space.bl_corner.y;
            sub.bl_corner.z = bl_corner.z + block_box.z;
            sub.box.x = space.box.x;
            sub.box.y = space.box.y;
            sub.box.z = space.ze() - (bl_corner.z + block_box.z);
            add_empty_space(spaces, sub);
        }
        // Do not increment i: the element swapped into position i must be checked.
    }
}
