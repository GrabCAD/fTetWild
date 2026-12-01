/* This file is part of PyMesh. Copyright (c) 2015 by Qingnan Zhou */
#include "MshLoader.h"

#include <algorithm>
#include <array>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <utility>
#include <vector>

#include "Exception.h"

using namespace PyMesh;

namespace {

void read_binary_delimiter(std::istream& in) {
    char ch;
    while (in.get(ch)) {
        if (ch == '\n')
            return;
        if (ch != ' ' && ch != '\t' && ch != '\r')
            throw IOError("Expected a newline before binary mesh data.");
    }
    throw IOError("Unexpected end of file before binary mesh data.");
}

template <typename T>
T read_binary(std::istream& in) {
    T value;
    if (!in.read(reinterpret_cast<char*>(&value), sizeof(value)))
        throw IOError("Unexpected end of binary mesh data.");
    return value;
}

std::vector<char> read_binary_records(std::istream& in, size_t count, size_t record_size) {
    if (count > static_cast<size_t>(std::numeric_limits<std::streamsize>::max()) / record_size)
        throw IOError("Binary mesh data is too large.");
    std::vector<char> data(count * record_size);
    if (!data.empty() && !in.read(data.data(), static_cast<std::streamsize>(data.size())))
        throw IOError("Unexpected end of binary mesh data.");
    return data;
}

template <typename T>
T read_record_value(const char* data) {
    T value;
    std::memcpy(&value, data, sizeof(value));
    return value;
}

size_t checked_index(int id, std::vector<bool>& seen) {
    const size_t count = seen.size();
    if (id <= 0 || static_cast<size_t>(id) > count)
        throw IOError("Mesh record index is out of range.");
    const size_t index = static_cast<size_t>(id - 1);
    if (seen[index])
        throw IOError("Duplicate mesh record index.");
    seen[index] = true;
    return index;
}

}

MshLoader::MshLoader(const std::string& filename) :
        m_binary(false), m_data_size(0), m_nodes_per_element(0), m_element_type(0) {
    std::ifstream fin(filename.c_str(), std::ios::in | std::ios::binary);

    if (!fin.is_open()) {
        std::stringstream err_msg;
        err_msg << "failed to open file \"" << filename << "\"";
//        return;
        throw IOError(err_msg.str());
    }
    // Parse header
    std::string buf;
    double version;
    int type;
    fin >> buf;
    if (buf != "$MeshFormat") { throw INVALID_FORMAT; }

    if (!(fin >> version >> type >> m_data_size))
        throw IOError("Invalid mesh format header.");
    m_binary = (type == 1);

    // Some sanity check.
    if (m_data_size != 8) {
        std::cerr << "Error: data size must be 8 bytes." << std::endl;
        throw NOT_IMPLEMENTED;
    }
    if (sizeof(int) != 4) {
        std::cerr << "Error: code must be compiled with int size 4 bytes." << std::endl;
        throw NOT_IMPLEMENTED;
    }

    // Read in extra info from binary header.
    if (m_binary) {
        read_binary_delimiter(fin);
        const int one = read_binary<int>(fin);
        if (one != 1) {
            std::cerr << "Warning: binary msh file " << filename
                << " is saved with different endianness than this machine."
                << std::endl;
            throw NOT_IMPLEMENTED;
        }
    }

    fin >> buf;
    if (buf != "$EndMeshFormat") { throw NOT_IMPLEMENTED; }

    while (!fin.eof()) {
        buf.clear();
        fin >> buf;
        if (buf == "$Nodes") {
            parse_nodes(fin);
            fin >> buf;
            if (buf != "$EndNodes") { throw INVALID_FORMAT; }
        } else if (buf == "$Elements") {
            parse_elements(fin);
            fin >> buf;
            if (buf != "$EndElements") { throw INVALID_FORMAT; }
        } else if (buf == "$NodeData") {
            parse_field(fin, m_node_fields);
            fin >> buf;
            if (buf != "$EndNodeData") { throw INVALID_FORMAT; }
        } else if (buf == "$ElementData") {
            parse_field(fin, m_element_fields);
            fin >> buf;
            if (buf != "$EndElementData") { throw INVALID_FORMAT; }
        } else if (fin.eof()) {
            break;
        } else {
            parse_unknown_field(fin, buf);
        }
    }
    const size_t num_nodes = static_cast<size_t>(m_nodes.size()) / 3;
    for (Eigen::Index i = 0; i < m_elements.size(); ++i)
        if (static_cast<size_t>(m_elements[i]) >= num_nodes)
            throw IOError("Mesh element references a missing node.");
    fin.close();
}

MshLoader::FieldNames MshLoader::get_node_field_names() const {
    FieldNames result;

    for (FieldMap::const_iterator itr = m_node_fields.begin();
            itr != m_node_fields.end(); itr++) {
        result.push_back(itr->first);
    }
    return result;
}

MshLoader::FieldNames MshLoader::get_element_field_names() const {
    FieldNames result;

    for (FieldMap::const_iterator itr = m_element_fields.begin();
            itr != m_element_fields.end(); itr++) {
        result.push_back(itr->first);
    }
    return result;
}

void MshLoader::parse_nodes(std::ifstream& fin) {
    size_t num_nodes = 0;
    if (!(fin >> num_nodes) ||
        num_nodes > static_cast<size_t>(std::numeric_limits<int>::max()) ||
        num_nodes > static_cast<size_t>(std::numeric_limits<Eigen::Index>::max()) / 3)
        throw IOError("Invalid mesh node count.");
    m_nodes.resize(num_nodes*3);
    std::vector<bool> seen(num_nodes, false);

    if (m_binary) {
        const size_t record_size = sizeof(int) + 3 * sizeof(Float);
        read_binary_delimiter(fin);
        const auto data = read_binary_records(fin, num_nodes, record_size);

        for (size_t i=0; i<num_nodes; i++) {
            const char* record = data.data() + i * record_size;
            const size_t node_idx = checked_index(read_record_value<int>(record), seen);
            for (size_t j=0; j<3; ++j)
                m_nodes[node_idx*3+j] = read_record_value<Float>(record + sizeof(int) + j * sizeof(Float));
        }
    } else {
        for (size_t i=0; i<num_nodes; i++) {
            int id;
            if (!(fin >> id))
                throw IOError("Invalid mesh node record.");
            const size_t node_idx = checked_index(id, seen);
            if (!(fin >> m_nodes[node_idx*3] >> m_nodes[node_idx*3+1] >> m_nodes[node_idx*3+2]))
                throw IOError("Invalid mesh node coordinates.");
        }
    }
    if (!m_nodes.allFinite()) {
        throw IOError("NaN or Inf detected in input file.");
//        return;
    }
}

void MshLoader::parse_elements(std::ifstream& fin) {
    size_t num_elements = 0;
    if (!(fin >> num_elements))
        throw IOError("Invalid mesh element count.");

    std::array<std::vector<int>, 4> elements_by_type;

    size_t nodes_per_element;

    if (m_binary) {
        read_binary_delimiter(fin);
        size_t elem_read = 0;
        while (elem_read < num_elements) {
            const int elem_type = read_binary<int>(fin);
            const int num_elems = read_binary<int>(fin);
            const int num_tags = read_binary<int>(fin);
            if (num_elems <= 0 || static_cast<size_t>(num_elems) > num_elements - elem_read || num_tags < 0)
                throw IOError("Invalid binary mesh element block.");
            nodes_per_element = num_nodes_per_elem_type(elem_type);
            std::vector<int>& elements = elements_by_type[elem_type - 2];

            for (int i=0; i<num_elems; i++) {
                read_binary<int>(fin);

                for (int j=0; j<num_tags; j++)
                    read_binary<int>(fin);

                for (size_t j=0; j<nodes_per_element; j++) {
                    const int idx = read_binary<int>(fin);
                    if (idx <= 0)
                        throw IOError("Invalid mesh element node index.");
                    elements.push_back(idx-1);
                }
            }

            elem_read += static_cast<size_t>(num_elems);
        }
    } else {
        for (size_t i=0; i<num_elements; i++) {
            int elem_num, elem_type, num_tags;
            if (!(fin >> elem_num >> elem_type >> num_tags) || num_tags < 0)
                throw IOError("Invalid mesh element record.");
            for (int j=0; j<num_tags; j++) {
                int tag;
                if (!(fin >> tag))
                    throw IOError("Invalid mesh element tag.");
            }
            nodes_per_element = num_nodes_per_elem_type(elem_type);
            std::vector<int>& elements = elements_by_type[elem_type - 2];

            for (size_t j=0; j<nodes_per_element; j++) {
                int idx;
                if (!(fin >> idx) || idx <= 0)
                    throw IOError("Invalid mesh element node index.");
                elements.push_back(idx-1); // msh index starts from 1.
            }
        }
    }

    auto copy_to_array = [&](
            const std::vector<int>& elements,
            const int nodes_per_element) {
        if (elements.size() % nodes_per_element != 0) {
            throw IOError("Parsing elements failed!");
        }
        m_elements.resize(elements.size());
        std::copy(elements.begin(), elements.end(), m_elements.data());
        m_nodes_per_element = nodes_per_element;
    };

    if (!elements_by_type[2].empty()) {
        copy_to_array(elements_by_type[2], 4);
        m_element_type = 4;
    } else if (!elements_by_type[3].empty()) {
        copy_to_array(elements_by_type[3], 8);
        m_element_type = 5;
    } else if (!elements_by_type[0].empty()) {
        copy_to_array(elements_by_type[0], 3);
        m_element_type = 2;
    } else if (!elements_by_type[1].empty()) {
        copy_to_array(elements_by_type[1], 4);
        m_element_type = 3;
    } else {
        // 0 elements, use triangle by default.
        m_element_type = 2;
        m_nodes_per_element = 3;
    }
}

void MshLoader::parse_field(std::ifstream& fin, FieldMap& fields) {
    size_t num_string_tags = 0;
    if (!(fin >> num_string_tags))
        throw IOError("Invalid mesh field string tags.");
    if (num_string_tags == 0)
        throw INVALID_FORMAT;
    std::string fieldname;
    for (size_t i=0; i<num_string_tags; i++) {
        std::string tag;
        fin >> std::ws;
        if (fin.peek() == '"') {
            fin.get();
            if (!std::getline(fin, tag, '"'))
                throw IOError("Invalid mesh field string tag.");
        } else if (!(fin >> tag)) {
            throw IOError("Invalid mesh field string tag.");
        }
        if (i == 0)
            fieldname = std::move(tag);
    }

    size_t num_real_tags = 0;
    if (!(fin >> num_real_tags))
        throw IOError("Invalid mesh field real tags.");
    for (size_t i=0; i<num_real_tags; i++) {
        Float tag;
        if (!(fin >> tag))
            throw IOError("Invalid mesh field real tag.");
    }

    size_t num_int_tags = 0;
    if (!(fin >> num_int_tags))
        throw IOError("Invalid mesh field integer tags.");
    if (num_int_tags < 3)
        throw INVALID_FORMAT;
    int num_components = 0;
    int num_entries = 0;
    for (size_t i=0; i<num_int_tags; i++) {
        int tag;
        if (!(fin >> tag))
            throw IOError("Invalid mesh field integer tag.");
        if (i == 1)
            num_components = tag;
        else if (i == 2)
            num_entries = tag;
    }
    if (num_components <= 0 || num_entries < 0 ||
        static_cast<size_t>(num_entries) >
            static_cast<size_t>(std::numeric_limits<Eigen::Index>::max()) / static_cast<size_t>(num_components))
        throw IOError("Invalid mesh field dimensions.");

    const size_t components = static_cast<size_t>(num_components);
    const size_t entries = static_cast<size_t>(num_entries);
    if (components > (std::numeric_limits<size_t>::max() - sizeof(int)) / sizeof(Float))
        throw IOError("Mesh field record is too large.");
    VectorF field(entries * components);
    std::vector<bool> seen(entries, false);
    if (m_binary) {
        const size_t record_size = sizeof(int) + components * sizeof(Float);
        read_binary_delimiter(fin);
        const auto data = read_binary_records(fin, entries, record_size);
        for (size_t i=0; i<entries; i++) {
            const char* record = data.data() + i * record_size;
            const size_t index = checked_index(read_record_value<int>(record), seen);
            for (size_t j=0; j<components; j++)
                field[index * components + j] =
                    read_record_value<Float>(record + sizeof(int) + j * sizeof(Float));
        }
    } else {
        for (size_t i=0; i<entries; i++) {
            int id;
            if (!(fin >> id))
                throw IOError("Invalid mesh field record.");
            const size_t index = checked_index(id, seen);
            for (size_t j=0; j<components; j++)
                if (!(fin >> field[index * components + j]))
                    throw IOError("Invalid mesh field value.");
        }
    }
    fields[fieldname] = std::move(field);
}

void MshLoader::parse_unknown_field(std::ifstream& fin,
        const std::string& fieldname) {
    std::cerr << "Warning: \"" << fieldname << "\" not supported yet.  Ignored." << std::endl;
    std::string endmark = fieldname.substr(0,1) + "End"
        + fieldname.substr(1,fieldname.size()-1);

    std::string buf;
    while (fin >> buf)
        if (buf == endmark)
            return;
    throw IOError("Unterminated mesh section: " + fieldname);
}

int MshLoader::num_nodes_per_elem_type(int elem_type) {
    size_t nodes_per_element = 0;
    switch (elem_type) {
        case 2:
            nodes_per_element = 3; // Triangle
            break;
        case 3:
            nodes_per_element = 4; // Quad
            break;
        case 4:
            nodes_per_element = 4; // Tet
            break;
        case 5:
            nodes_per_element = 8; // hexahedron
            break;
        default:
            std::cerr << "Warning: Element type (" << elem_type << ") is not supported yet."
                << std::endl;
            throw NOT_IMPLEMENTED;
    }
    return nodes_per_element;
}