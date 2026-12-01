// This file is part of fTetWild, a software for generating tetrahedral meshes.
//
// Copyright (C) 2019 Yixin Hu <yixin.hu@nyu.edu>
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
//

#include <floattetwild/Mesh.hpp>
#include <floattetwild/LocalOperations.h>

#include <geogram/mesh/mesh_partition.h>


#include <algorithm>
#include <numeric>

namespace floatTetWild {

	void Mesh::one_ring_vertex_coloring(std::vector<Scalar> &colors) const
	{
		colors.resize(tet_vertices.size());
		std::fill(colors.begin(), colors.end(), -1);
		if (colors.empty())
			return;
		colors[0] = 0;

		std::vector<int> used_by(1, -1);

		for(int i = 1; i < tet_vertices.size(); ++i)
		{
			const auto &v = tet_vertices[i];
			if(v.is_removed)
				continue;

			for(const auto &t : v.conn_tets)
			{
				for(int j = 0; j < 4; ++j)
				{
					const int color = static_cast<int>(colors[tets[t][j]]);
					if (color >= 0)
						used_by[color] = i;
				}
			}

			size_t first_available_col = 0;
			while (first_available_col < used_by.size() && used_by[first_available_col] == i)
				++first_available_col;
			if (first_available_col == used_by.size())
				used_by.push_back(-1);
			colors[i] = static_cast<Scalar>(first_available_col);
		}
	}

	void Mesh::one_ring_vertex_sets(const int threshold, std::vector<std::vector<int>> &concurrent_sets, std::vector<int> &serial_set) const
	{
		std::vector<Scalar> colors;
		one_ring_vertex_coloring(colors);
		int max_c = -1;
		for(const auto c : colors)
			max_c = std::max(max_c, int(c));

		concurrent_sets.clear();
		concurrent_sets.resize(max_c+1);
		serial_set.clear();

		for(size_t i = 0; i < colors.size(); ++i)
		{
			const int col = colors[i];
			//removed vertex
			if(col < 0)
				serial_set.push_back(i);
			else
				concurrent_sets[col].push_back(i);
		}



		for(int i = concurrent_sets.size() -1; i >= 0; --i)
		{
			if(concurrent_sets[i].size() < threshold)
			{
				serial_set.insert(serial_set.end(), concurrent_sets[i].begin(), concurrent_sets[i].end());
				concurrent_sets.erase(concurrent_sets.begin()+i);
			}
		}
	}


	void Mesh::one_ring_edge_set(const std::vector<std::array<int, 2>> &edges, const std::vector<bool>& v_is_removed, const std::vector<bool>& f_is_removed,
	        const std::vector<std::unordered_set<int>>& conn_fs, const std::vector<Vector3>& input_vertices, std::vector<int> &safe_set)
	{
		one_ring_edge_set(edges, v_is_removed, f_is_removed, conn_fs, input_vertices, safe_set, nullptr);
	}

	void Mesh::one_ring_edge_set(const std::vector<std::array<int, 2>> &edges, const std::vector<bool>& v_is_removed, const std::vector<bool>& f_is_removed,
	        const std::vector<std::unordered_set<int>>& conn_fs, const std::vector<Vector3>& input_vertices, std::vector<int> &safe_set, std::mt19937* generator)
	{
		std::vector<int> indices(edges.size());
		std::iota(std::begin(indices), std::end(indices), 0);
		if (generator)
			std::shuffle(indices.begin(), indices.end(), *generator);
		else
			floatTetWild::Random::shuffle(indices);

		std::vector<bool> unsafe_face(f_is_removed.size(), false);
		safe_set.clear();
		for(const int e_id : indices)
		{
			const auto e = edges[e_id];
			if(v_is_removed[e[0]] || v_is_removed[e[1]])
				continue;

			bool ok = true;


			for(const int f : conn_fs[e[0]])
			{
				if(f_is_removed[f])
					continue;

				if(unsafe_face[f])
				{
					ok=false;
					break;
				}
			}
			if(!ok)
				continue;
			for(const int f : conn_fs[e[1]])
			{
				if(f_is_removed[f])
					continue;

				if(unsafe_face[f])
				{
					ok=false;
					break;
				}
			}
			if(!ok)
				continue;

			safe_set.push_back(e_id);

			for(const int f : conn_fs[e[0]])
			{
				if(f_is_removed[f])
					continue;

				assert(!unsafe_face[f]);
				unsafe_face[f]=true;
			}
			for(const int f : conn_fs[e[1]])
			{
				if(f_is_removed[f])
					continue;

				// assert(!unsafe_face[f]);
				unsafe_face[f]=true;
			}
		}
	}


	void Mesh::partition(const int n_parts, std::vector<std::vector<int>> &tets_id) const
	{
		GEO::Mesh M;
		// Setup vertices
		M.vertices.create_vertices((int) tet_vertices.size());
		for (int i = 0; i < (int) M.vertices.nb(); ++i) {
			GEO::vec3 &p = M.vertices.point(i);
			p[0] = tet_vertices[i][0];
			p[1] = tet_vertices[i][1];
			p[2] = tet_vertices[i][2];
		}

		M.cells.create_tets((int) get_t_num());

		int c = 0;
		for (int index = 0; index < (int) tets.size(); ++index) {
			if(tets[index].is_removed)
				continue;

			for (int lv = 0; lv < 4; ++lv) {
				M.cells.set_vertex(c, lv, tets[index][lv]);
			}

			++c;
		}
		M.cells.connect();

		{
			c = 0;
			GEO::Attribute<int> original_indices(M.cells.attributes(), "indices");
			for (int index = 0; index < (int) tets.size(); ++index) {
				if(tets[index].is_removed)
					continue;
				original_indices[c] = index;
				++c;
			}
		}

		GEO::vector<GEO::index_t> facet_ptr, tet_ptr;
		GEO::mesh_partition(M, GEO::MESH_PARTITION_HILBERT, facet_ptr, tet_ptr, n_parts);
		//GEO::MESH_PARTITION_CONNECTED_COMPONENTS

		GEO::Attribute<int> original_indices(M.cells.attributes(), "indices");

		tets_id.clear();
		tets_id.resize(tet_ptr.size()-1);
		for(int i = 0; i < tet_ptr.size()-1; ++i)
		{
			for(int j = tet_ptr[i]; j < tet_ptr[i+1]; ++j)
				tets_id[i].push_back(original_indices[j]);
		}


	}

}