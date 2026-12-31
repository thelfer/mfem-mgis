/*!
 * \file   src/MeshDiscretization.cxx
 * \brief  This file implements the `MeshDiscretization` class
 * \author Thomas Helfer
 * \date 16/12/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <regex>
#include <cctype>
#include <utility>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <set>
#include <mfem/general/error.hpp>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/mesh/pmesh.hpp>
#include <mfem/fem/pfespace.hpp>
#endif
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#ifdef MGIS_HAVE_TFEL
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#endif /* MGIS_HAVE_TFEL */
#include "MFEMMGIS/MeshDiscretization.hxx"

namespace mfem_mgis {

  /*!
   * \brief remove extra spaces on the right
   * \param[in] s: string
   * \return the trimmed string
   */
  [[nodiscard]] static std::string trim_right(const std::string& s) noexcept {
    auto r = std::string{s};
    r.erase(std::find_if(r.rbegin(), r.rend(),
                         [](std::string::value_type ch) {
                           return !std::isspace(static_cast<unsigned char>(ch));
                         })
                .base(),
            r.end());
    return r;
  }

#ifdef MFEM_USE_MED

  /*!
   * \brief Extract the file extension
   * \param[in] s: string corresponding to a file name
   * \return the file extension, an empty string if none
   */
  static std::string getFileExt(const std::string& s) {
    size_t i = s.rfind('.', s.length());
    if (i != std::string::npos) {
      return (s.substr(i + 1, s.length() - i));
    }

    return ("");
  }  // end of getFileExt

#endif /* MFEM_USE_MED */

  /*!
   * \brief load a mesh (sequential)
   *
   * This function is called exclusively from constructor paths: as for
   * them, errors are reported by throwing exceptions.
   *
   * \param[in] may_throw: dummy attribute to indicate that this function
   * may throw
   * \param[in, out] ctx: execution context
   * \param[in] mesh_name: mesh file name
   * \param[in] generate_edges: if non zero, edges are generated
   * \param[in] refine: if non zero, the mesh is prepared for refinement
   * \return the mesh
   *
   * \note MED format is handled in addition to standard MFEM
   * input formats.
   */
  static std::shared_ptr<Mesh<false>> loadMeshSequential(
      attributes::MayThrow,
      mgis::Context& ctx,
      const std::string& mesh_name,
      int generate_edges = 0,
      int refine = 1,
      bool /* fix_orientation */ = true) {
    CatchTimeSection(ctx, "Mesh::LoadMesh");
    // MFEM aborts the process if the file does not exist
    if (!std::ifstream(mesh_name).good()) {
      raise("can't open mesh file '" + mesh_name + "'");
    }
#ifdef MFEM_USE_MED
    const auto extension = getFileExt(mesh_name);
    if (extension == "med") {
      auto medmesh = std::make_shared<Mesh<false>>();
      std::string per_name = mesh_name;
      per_name.replace(per_name.length() - 4, 4, ".per");
      std::ifstream per_file(per_name.c_str());
      if (per_file.good()) {
        medmesh->ImportMED(mesh_name, 0, per_name);
      } else {
        medmesh->ImportMED(mesh_name, 0, "");
      }
      // medmesh->CheckElementOrientation(fix_orientation);
      // medmesh->CheckBdrElementOrientation(fix_orientation);
      return medmesh;
    }
#endif /* MFEM_USE_MED */
    auto smesh = std::make_shared<Mesh<false>>(mesh_name.c_str(),
                                               generate_edges, refine);
    return smesh;
  }  // end of loadMeshSequential

  static std::shared_ptr<Mesh<true>> loadMeshParallel(
      attributes::MayThrow, mgis::Context& ctx,
      const std::string& mesh_name) {
    CatchTimeSection(ctx, "Mesh::LoadMeshInParallel");
#ifdef MFEM_USE_MED
    const auto extension = getFileExt(mesh_name);
    if (extension == "med") {
      raise("the 'Restart' mode is not handled with the '.med' file format");
    }
#endif /* MFEM_USE_MED */
#ifdef MFEM_USE_MPI
    int myid;
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);

    std::string fname(mfem::MakeParFilename(mesh_name, myid));
    std::ifstream ifs(fname);
    // the mesh is built by all the processes together
    if (!isTrueOnAllProcesses(MPI_COMM_WORLD, ifs.good())) {
      raise("can't open the checkpoint file '" + fname +
            "' or the one of another process");
    }
    auto smesh = std::make_shared<Mesh<true>>(Mesh<true>(MPI_COMM_WORLD, ifs));
    //    auto smesh = std::make_shared<Mesh<true>>(mesh_name.c_str(),
    //                                               generate_edges, refine);
    return smesh;
#else
    raise(
        "the 'Restart' mode is not compatible with sequential computations: "
        "unable to load the mesh file '" +
        mesh_name + "'");
#endif
  }  // end of loadMeshParallel

  static bool isValidMeshObjectName(const std::string& n) {
    if (n.empty()) {
      return false;
    }
    auto p = n.begin();
    if (std::isdigit(static_cast<unsigned char>(*p))) {
      return false;
    }
    for (; p != n.end(); ++p) {
      if ((!std::isalpha(static_cast<unsigned char>(*p))) &&
          (!(std::isdigit(static_cast<unsigned char>(*p)))) && (*p != '_')) {
        return false;
      }
      if (std::isspace(static_cast<unsigned char>(*p))) {
        return false;
      }
    }
    return true;
  }  // end of isValidMeshObjectName

  /*!
   * \brief default names of the boundaries of a Cartesian mesh
   * \param[in] d: space dimension of the mesh
   * \return the map between the boundary attributes and the default names of
   * the boundaries
   * \note the boundary attributes are those generated by MFEM's
   * MakeCartesian1D, MakeCartesian2D and MakeCartesian3D functions: in 1D the
   * boundaries are the two extremities of the segment; in 2D the boundaries are
   * the four sides of the square; in 3D the boundaries are the six faces of the
   * cube
   */
  [[nodiscard]] static std::map<size_type, std::string> cartesianBoundaryNames(
      size_type d) {
    if (d == 1) {
      return {{1, "left"}, {2, "right"}};
    }
    if (d == 2) {
      return {{1, "bottom"}, {2, "right"}, {3, "top"}, {4, "left"}};
    }
    return {{1, "bottom"}, {2, "front"}, {3, "right"},
            {4, "rear"},   {5, "left"},  {6, "top"}};
  }  // end of cartesianBoundaryNames

  /*!
   * \brief build a Cartesian mesh
   * \param[in] throwing: dummy attribute to indicate that this function may
   * throw
   * \param[in] params: parameters describing the Cartesian mesh
   * \return the generated mesh
   *
   * The following parameters are expected:
   *
   * - `SpaceDimension` (int): spatial dimension of the mesh. Allowed values
   *   are 1, 2 and 3.
   * - `Lengths` (array): lengths of the mesh along each axis. The size of the
   *   array shall be the space dimension and each value shall be strictly
   *   positive.
   * - `CenterPosition` (array): position of the center of the mesh. The size
   *   of the array shall be the space dimension.
   * - `NumberOfElements` (array): number of elements along each axis. The
   *   size of the array shall be the space dimension and each value shall be
   *   a strictly positive integer.
   * - `Material` (string): name of the material filling the mesh. The default
   *   name is `line` in 1D, `square` in 2D and `cube` in 3D.
   * - `Boundaries` (map): mapping between the default names of the boundaries
   *   and their new names. The default names are `left`, `right`, `bottom`,
   *   `top`, `front` and `rear` (the latter two being only available in 3D).
   *
   * The material and the boundaries are named so that they can be referred to
   * by their name. The names shall be valid and unique.
   */
  [[nodiscard]] static std::shared_ptr<Mesh<false>> makeCartesianMesh(
      attributes::Throwing, const Parameters& params) {
    auto validator =
        ParametersValidator{}
            .add(
                "SpaceDimension", "spatial dimension of the mesh",
                [](Context& ctx, const Parameter& p) noexcept -> bool {
                  if (!is<int>(p)) {
                    return ParametersValidator::reportUnmatchedTypeError(
                        ctx, "SpaceDimension");
                  }
                  const auto d = get<int>(throwing, p);
                  if ((d < 1) || (d > 3)) {
                    return ctx.registerErrorMessage(
                        "parameter 'SpaceDimension' must be 1, "
                        "2 or 3");
                  }
                  return true;
                },
                ParametersValidator::AddArguments{.required = true})
            .add<std::vector<Parameter>>("Lengths",
                                         "lengths of the mesh along each axis",
                                         {.required = true})
            .add<std::vector<Parameter>>("CenterPosition",
                                         "position of the center of the mesh",
                                         {.required = true})
            .add<std::vector<Parameter>>("NumberOfElements",
                                         "number of elements along each axis",
                                         {.required = true})
            .add<std::string>("Material",
                              "name of the material filling the mesh")
            .add<Parameters>(
                "Boundaries",
                "mapping between the default names of the boundaries and "
                "their new names");
    validator.validate(throwing, params);
    const auto d = get<int>(throwing, params, "SpaceDimension");
    const auto checkSize = [d](const std::string& n,
                               const std::vector<Parameter>& values) {
      if (static_cast<size_type>(values.size()) != d) {
        raise("the parameter '" + n + "' must contain " + std::to_string(d) +
              " values");
      }
    };
    // lengths along each axis
    const auto& lengths_values =
        get<std::vector<Parameter>>(throwing, params, "Lengths");
    checkSize("Lengths", lengths_values);
    auto lengths = std::vector<real>{};
    lengths.reserve(lengths_values.size());
    for (const auto& v : lengths_values) {
      if (!is<double>(v)) {
        raise("the values of the parameter 'Lengths' must be numbers");
      }
      const auto l = get<double>(throwing, v);
      if (l <= 0) {
        raise(
            "the values of the parameter 'Lengths' must be strictly "
            "positive");
      }
      lengths.push_back(l);
    }
    // position of the center of the mesh
    const auto& center_values =
        get<std::vector<Parameter>>(throwing, params, "CenterPosition");
    checkSize("CenterPosition", center_values);
    auto center = std::vector<real>{};
    center.reserve(center_values.size());
    for (const auto& v : center_values) {
      if (!is<double>(v)) {
        raise("the values of the parameter 'CenterPosition' must be numbers");
      }
      center.push_back(get<double>(throwing, v));
    }
    // number of elements along each axis
    const auto& nels_values =
        get<std::vector<Parameter>>(throwing, params, "NumberOfElements");
    checkSize("NumberOfElements", nels_values);
    auto nels = std::vector<int>{};
    nels.reserve(nels_values.size());
    for (const auto& v : nels_values) {
      if (!is<int>(v)) {
        raise(
            "the values of the parameter 'NumberOfElements' must be integers");
      }
      const auto n = get<int>(throwing, v);
      if (n <= 0) {
        raise(
            "the values of the parameter 'NumberOfElements' must be "
            "strictly positive");
      }
      nels.push_back(n);
    }
    // generating the mesh
    std::shared_ptr<Mesh<false>> mesh;
    if (d == 1) {
      mesh = std::make_shared<Mesh<false>>(
          Mesh<false>::MakeCartesian1D(nels[0], lengths[0]));
    } else if (d == 2) {
      mesh = std::make_shared<Mesh<false>>(Mesh<false>::MakeCartesian2D(
          nels[0], nels[1], mfem::Element::QUADRILATERAL, false, lengths[0],
          lengths[1]));
    } else {
      mesh = std::make_shared<Mesh<false>>(Mesh<false>::MakeCartesian3D(
          nels[0], nels[1], nels[2], mfem::Element::HEXAHEDRON, lengths[0],
          lengths[1], lengths[2]));
    }
    // moving the center of the mesh to the expected position
    auto offset = center;
    for (size_type i = 0; i != d; ++i) {
      offset[i] -= lengths[i] / 2;
    }
    for (int i = 0; i != mesh->GetNV(); ++i) {
      auto* x = mesh->GetVertex(i);
      for (int j = 0; j != d; ++j) {
        x[j] += offset[j];
      }
    }
    // naming the material and the boundaries
    auto boundary_names = cartesianBoundaryNames(d);
    auto material_name = std::string{};
    if (contains(params, "Material")) {
      material_name = get<std::string>(throwing, params, "Material");
    } else if (d == 1) {
      material_name = "line";
    } else if (d == 2) {
      material_name = "square";
    } else {
      material_name = "cube";
    }
    if (contains(params, "Boundaries")) {
      const auto& overrides = get<Parameters>(throwing, params, "Boundaries");
      for (const auto& [default_name, new_name] : overrides) {
        auto found = false;
        for (auto& [attr, name] : boundary_names) {
          if (name == default_name) {
            name = get<std::string>(throwing, new_name);
            found = true;
            break;
          }
        }
        if (!found) {
          raise("there is no boundary named '" + default_name + "'");
        }
      }
    }
    // the names shall be valid and unique
    auto names = std::vector<std::string>{material_name};
    for (const auto& [attr, name] : boundary_names) {
      names.push_back(name);
    }
    auto seen = std::set<std::string>{};
    for (const auto& n : names) {
      if (!isValidMeshObjectName(n)) {
        raise("'" + n + "' is not a valid name for the material or a boundary");
      }
      if (seen.contains(n)) {
        raise("the name '" + n + "' is multiply defined");
      }
      seen.insert(n);
    }
    // declaring the material and the boundaries
    auto volume = mfem::Array<int>(1);
    volume[0] = 1;
    mesh->attribute_sets.SetAttributeSet(material_name, volume);
    for (const auto& [attr, name] : boundary_names) {
      auto a = mfem::Array<int>(1);
      a[0] = attr;
      mesh->bdr_attribute_sets.SetAttributeSet(name, a);
    }
    return mesh;
  }  // end of makeCartesianMesh

  /*!
   * \brief build a mesh from the parameters describing the mesh generator
   * \param[in] throwing: dummy attribute to indicate that this function may
   * throw
   * \param[in] params: parameters
   * \return the generated mesh
   */
  [[nodiscard]] static std::shared_ptr<Mesh<false>> makeMesh(
      attributes::Throwing, const Parameters& params) {
    const auto [n, gen_params] = extractFactoryArgument(
        throwing,
        get<Parameters>(throwing, params, MeshDiscretization::MeshGenerator));
    if (n == "CartesianMesh") {
      return makeCartesianMesh(throwing, gen_params);
    }
    raise("unsupported mesh generator '" + n + "'");
  }  // end of makeMesh

  /*!
   * \brief build the sequential mesh either from a mesh file or from the mesh
   * generator
   * \param[in] throwing: dummy attribute to indicate that this function may
   * throw
   * \param[in, out] ctx: execution context
   * \param[in] params: parameters
   * \return the sequential mesh
   */
  [[nodiscard]] static std::shared_ptr<Mesh<false>> makeSequentialMesh(
      attributes::Throwing, mgis::Context& ctx, const Parameters& params) {
    if (contains(params, MeshDiscretization::MeshGenerator)) {
      return makeMesh(throwing, params);
    }
    const auto& mesh_file =
        get<std::string>(throwing, params, MeshDiscretization::MeshFileName);
    return loadMeshSequential(may_throw, ctx, mesh_file, 0, 1, true);
  }  // end of makeSequentialMesh

  [[nodiscard]] static size_type count(
      const std::map<size_type, std::string>& names,
      const std::string& name) noexcept {
    auto c = size_type{};
    for (const auto& [id, n] : names) {
      static_cast<void>(id);
      if (n == name) {
        ++c;
      }
    }
    return c;
  }  // end of count

  [[nodiscard]] static std::optional<size_type> key(
      const std::map<size_type, std::string>& names,
      const std::string& name) noexcept {
    for (const auto& [id, n] : names) {
      if (n == name) {
        return id;
      }
    }
    return {};
  }  // end of key

  [[nodiscard]] static bool setMeshObjectNames(
      Context& ctx,
      std::map<size_type, std::string>& ids,
      const std::map<size_type, std::string>& nids,
      const mfem::Array<size_type>& attributes,
      const std::string& m,
      const std::string& t) noexcept {
    // checks that the given identifiers are ok
    for (const auto& [a, n] : nids) {
      if (count(nids, n) != 1) {
        return ctx.registerErrorMessage(m + ": name " + n +
                                        " multiply defined");
      }
      if (attributes.Find(a) == -1) {
        return ctx.registerErrorMessage(m + ": no " + t +
                                        " associated with attribute '" +
                                        std::to_string(a) + "'");
      }
      if (!isValidMeshObjectName(n)) {
        return ctx.registerErrorMessage(m + ": " + n + " is not a valid " + t +
                                        " identifier");
      }
      auto oa = key(ids, n);
      if (oa.has_value()) {
        if (*oa != a) {
          return ctx.registerErrorMessage(
              m + ": name " + n + " is already associated to another " + t);
        }
      }
      const auto p = ids.find(a);
      if (p != ids.end()) {
        if (p->second != n) {
          warning(getDefaultLogStream(), m, ": overwritting ", t, " name '",
                  p->second, "' by '", n, "'");
        }
      }
    }
    for (const auto& [a, n] : nids) {
      const auto p = ids.find(a);
      if (p != ids.end()) {
        ids.erase(p);
      }
    }
    // declaring attributes
    ids.insert(nids.begin(), nids.end());
    return true;
  }  // end of setMeshObjectNames

  template <bool parallel>
  static void updateNamesFromAttributesSets(
      attributes::Throwing,
      std::map<size_type, std::string>& materials_names,
      std::map<size_type, std::string>& boundaries_names,
      const Mesh<parallel>& mesh) {
    // checks
    for (const auto& [id, n] : materials_names) {
      if (count(materials_names, n) != 1) {
        raise("material name '" + n + "' multiply defined");
      }
      if (count(boundaries_names, n) != 0) {
        raise("material name '" + n + "' also defined as a boundary name");
      }
    }
    for (const auto& [id, n] : boundaries_names) {
      // the name can't also be a material name, we checked that in the previous
      // loop
      if (count(boundaries_names, n) != 1) {
        raise("boundary name '" + n + "' multiply defined");
      }
    }
    //
    const auto& attr_sets = mesh.attribute_sets;
    const auto& bdr_attr_sets = mesh.bdr_attribute_sets;
    const auto mnames = attr_sets.GetAttributeSetNames();
    const auto bnames = bdr_attr_sets.GetAttributeSetNames();
    for (const auto& an : attr_sets.GetAttributeSetNames()) {
      if (!attr_sets.AttributeSetExists(an)) {
        // This seems very unlikely
        continue;
      }
      if (bdr_attr_sets.AttributeSetExists(an)) {
        warning(getDefaultLogStream(), "ignoring attribute set '", an,
                "' whose name is also associated to a boundary attribute "
                "set");
        continue;
      }
      const auto& mids = attr_sets.GetAttributeSet(an);
      if (mids.Size() != 1) {
        warning(getDefaultLogStream(), "ignoring attribute set '", an,
                "' which is associated to multiple materials");
        continue;
      }
      // attributes may have extra spaces on the right.
      // At this stage, I don't know if it comes from MED convertion of GMSH,
      // but it is better to get rid of them
      const auto n = trim_right(an);
      if (count(boundaries_names, n) != 0) {
        warning(getDefaultLogStream(), "ignoring attribute set '", n,
                "' which is associated by the user to a boundary");
        continue;
      }
      if (count(materials_names, n) != 0) {
        warning(getDefaultLogStream(), "ignoring attribute set '", n,
                "' which is already associated by the user to a material");
        continue;
      }
      if (materials_names.find(mids[0]) != materials_names.end()) {
        warning(getDefaultLogStream(), "ignoring attribute set '", n,
                "' for material (", mids[0],
                ") which is already named by the user");
        continue;
      }
      if (!isValidMeshObjectName(n)) {
        warning(getDefaultLogStream(), "ignoring attribute set '", n,
                "' for material (", mids[0], ") as it is not a valid name");
        continue;
      }
      materials_names.insert({mids[0], n});
    }
    for (const auto& an : bdr_attr_sets.GetAttributeSetNames()) {
      if (!bdr_attr_sets.AttributeSetExists(an)) {
        // This seems very unlikely
        continue;
      }
      if (attr_sets.AttributeSetExists(an)) {
        warning(getDefaultLogStream(), "ignoring boundary attribute set '", an,
                "' whose name is also associated to a material attribute "
                "set");
        continue;
      }
      const auto& bids = bdr_attr_sets.GetAttributeSet(an);
      if (bids.Size() != 1) {
        warning(getDefaultLogStream(), "ignoring boundary attribute set '", an,
                "' which is associated to multiple materials");
        continue;
      }
      const auto n = trim_right(an);
      if (count(boundaries_names, n) != 0) {
        warning(getDefaultLogStream(), "ignoring boundary attribute set '", n,
                "' which is associated by the user to a boundary");
        continue;
      }
      if (count(materials_names, n) != 0) {
        warning(getDefaultLogStream(), "ignoring boundary attribute set '", n,
                "' which is already associated by the user to a material");
        continue;
      }
      if (boundaries_names.find(bids[0]) != boundaries_names.end()) {
        warning(getDefaultLogStream(), "ignoring boundary attribute set '", n,
                "' for boundary (", bids[0],
                ") which is already named by the user");
        continue;
      }
      if (!isValidMeshObjectName(n)) {
        warning(getDefaultLogStream(), "ignoring attribute set '", n,
                "' for boundary (", bids[0], ") as it is not a valid name");
        continue;
      }
      boundaries_names.insert({bids[0], n});
    }
  }  // end of updateNamesFromAttributesSets

  const char* const MeshDiscretization::Parallel = "Parallel";
  const char* const MeshDiscretization::MeshFileName = "MeshFileName";
  const char* const MeshDiscretization::MeshGenerator = "MeshGenerator";
  const char* const MeshDiscretization::MeshReadMode = "MeshReadMode";
  const char* const MeshDiscretization::Materials = "Materials";
  const char* const MeshDiscretization::Boundaries = "Boundaries";
  const char* const MeshDiscretization::Points = "Points";
  const char* const MeshDiscretization::PointsSets = "PointsSets";
  const char* const MeshDiscretization::NumberOfUniformRefinements =
      "NumberOfUniformRefinements";
  const char* const MeshDiscretization::GeneralVerbosityLevel =
      "GeneralVerbosityLevel";

  [[nodiscard]] static std::optional<std::vector<size_type>>
  selectMeshObjectsIdentifiers(Context& ctx,
                               const mfem::Array<size_type>& attributes,
                               const size_type id,
                               const std::string& t,
                               const std::string& m) noexcept {
    if (attributes.Find(id) == -1) {
      return ctx.registerErrorMessage(m + ": no " + t +
                                      " associated with attribute '" +
                                      std::to_string(id) + "'");
    }
    return std::vector<size_type>{id};
  }  // end of selectMeshObjectsIdentifiers

  [[nodiscard]] static std::optional<std::vector<size_type>>
  selectMeshObjectsIdentifiers(Context& ctx,
                               const std::map<size_type, std::string>& names,
                               const std::string& id,
                               const std::string& t,
                               const std::string& m) noexcept {
    auto r = std::vector<size_type>{};
    try {
      std::regex e(id);
      for (const auto& [a, n] : names) {
        if (std::regex_match(n, e)) {
          r.push_back(a);
        }
      }
      if (r.empty()) {
        return ctx.registerErrorMessage(
            m + ": no " + t + " matching regular expression '" + id + "'");
      }
    } catch (std::exception&) {
      return ctx.registerErrorMessage(m + ": invalid regular expression '" +
                                      id + "'");
    }
    return r;
  }  // end of selectMeshObjectsIdentifiers

  [[nodiscard]] static std::optional<std::vector<size_type>>
  selectMeshObjectsIdentifiers(Context& ctx,
                               const mfem::Array<size_type>& attributes,
                               const std::map<size_type, std::string>& names,
                               const std::vector<Parameter>& ids,
                               const std::string& t,
                               const std::string& m) noexcept {
    if (ids.empty()) {
      return ctx.registerErrorMessage(m + ": empty list of identifiers");
    }
    auto r = std::vector<size_type>{};
    auto append = [&ctx, &r, &m](const auto& nids) -> bool {
      for (const auto& id : nids) {
        if (std::find(std::cbegin(r), std::cend(r), id) != std::cend(r)) {
          return ctx.registerErrorMessage(m + ": identifier '" +
                                          std::to_string(id) +
                                          "' multiply selected");
        }
        r.push_back(id);
      }
      return true;
    };
    for (const auto& id : ids) {
      if (is<size_type>(id)) {
        const auto i = get<size_type>(throwing, id);
        const auto oids =
            selectMeshObjectsIdentifiers(ctx, attributes, i, t, m);
        if (isInvalid(oids)) {
          return {};
        }
        if (!append(*oids)) {
          return {};
        }
      } else if (is<std::string>(id)) {
        const auto& n = get<std::string>(throwing, id);
        const auto oids = selectMeshObjectsIdentifiers(ctx, names, n, t, m);
        if (isInvalid(oids)) {
          return {};
        }
        if (!append(*oids)) {
          return {};
        }
      } else {
        return ctx.registerErrorMessage(m + ": invalid parameter");
      }
    }
    return r;
  }  // end of selectMeshObjectsIdentifiers

  [[nodiscard]] static std::optional<std::vector<size_type>>
  selectMeshObjectsIdentifiers(Context& ctx,
                               const mfem::Array<size_type>& attributes,
                               const std::map<size_type, std::string>& names,
                               const Parameter& p,
                               const std::string& t,
                               const std::string& m) noexcept {
    if (is<size_type>(p)) {
      const auto id = get<size_type>(throwing, p);
      return selectMeshObjectsIdentifiers(ctx, attributes, id, t, m);
    } else if (is<std::string>(p)) {
      const auto& id = get<std::string>(throwing, p);
      return selectMeshObjectsIdentifiers(ctx, names, id, t, m);
    }
    if (!is<std::vector<Parameter>>(p)) {
      return ctx.registerErrorMessage(m + ": invalid parameter type");
    }
    const auto& ids = get<std::vector<Parameter>>(throwing, p);
    return selectMeshObjectsIdentifiers(ctx, attributes, names, ids, t, m);
  }  // end of selectMeshObjectsIdentifiers

  //! \brief Implementation class for MeshDiscretization using the PIMPL idiom
  struct MeshDiscretization::Implementation {
    /*!
     * \brief report an error when no parallel mesh is defined
     * \note This function never returns and aborts the computation
     */
    [[noreturn]] static void reportInvalidParallelMesh() noexcept {
      mfem::mfem_error(
          "MeshDiscretization::reportInvalidParallelMesh: "
          "no parallel mesh defined");
    }  // end of reportInvalidParallelMesh

    /*!
     * \brief report an error when no sequential mesh is defined
     * \note This function never returns and aborts the computation
     */
    [[noreturn]] static void reportInvalidSequentialMesh() noexcept {
      mfem::mfem_error(
          "MeshDiscretization::reportInvalidSequentialMesh: "
          "no sequential mesh defined");
    }  // end of reportInvalidSequentialMesh

    /*!
     * \brief return the space dimension of the mesh
     * \param[in] m: mesh discretization implementation
     * \return the space dimension
     */
    [[nodiscard]] static size_type getSpaceDimension(
        const Implementation& m) noexcept {
      if (m.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return m.getMeshPointer<true>()->SpaceDimension();
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      return m.getMeshPointer<false>()->SpaceDimension();
    }

    /*!
     * \brief return the materials attributes
     * \param[in] m: mesh discretization implementation
     * \return the materials attributes
     */
    static const mfem::Array<size_type>& getMaterialsAttributes(
        const Implementation& m) noexcept {
      if (m.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        const auto& mesh = *(m.getMeshPointer<true>());
        return mesh.attributes;
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      const auto& mesh = *(m.getMeshPointer<false>());
      return mesh.attributes;
    }  // end of getMaterialsAttributes

    /*!
     * \brief return the boundaries attributes
     * \param[in] m: mesh discretization implementation
     * \return the boundaries attributes
     */
    static const mfem::Array<size_type>& getBoundariesAttributes(
        const Implementation& m) noexcept {
      if (m.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        const auto& mesh = *(m.getMeshPointer<true>());
        return mesh.bdr_attributes;
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      const auto& mesh = *(m.getMeshPointer<false>());
      return mesh.bdr_attributes;
    }  // end of getBoundariesAttributes

#ifdef MGIS_HAVE_TFEL
    /*!
     * \brief add points from parameters
     * \param[in, out] m: mesh discretization implementation
     * \param[in] parameters: parameters containing point definitions
     */
    static void addPoints(attributes::Throwing,
                          MeshDiscretization::Implementation& m,
                          const Parameters& parameters) {
      auto ctx = Context{};
      auto or_raise = ctx.getThrowingFailureHandler();
      const auto d = getSpaceDimension(m);
      if ((d != 2) && (d != 3)) {
        raise("can only add points in 2D or 3D");
      }
      for (const auto& [n, p] : parameters) {
        if (d == 2) {
          const auto pt = makePoint<2>(ctx, p) | or_raise;
          m.addPoint(ctx, n, pt) | or_raise;
        } else {
          const auto pt = makePoint<3>(ctx, p) | or_raise;
          m.addPoint(ctx, n, pt) | or_raise;
        }
      }
    }  // end of addPoints

    /*!
     * \brief add points sets from parameters
     * \param[in, out] m: mesh discretization implementation
     * \param[in] parameters: parameters containing points set definitions
     */
    static void addPointsSets(attributes::Throwing,
                              MeshDiscretization::Implementation& m,
                              const Parameters& parameters) {
      auto ctx = Context{};
      auto or_raise = ctx.getThrowingFailureHandler();
      const auto d = getSpaceDimension(m);
      if ((d != 2) && (d != 3)) {
        raise("can only add points sets in 2D or 3D");
      }
      for (const auto& [n, p] : parameters) {
        if (d == 2) {
          const auto pts =
              makePointsSet<2>(ctx, m.pointsSets2D, m.points2D, p) | or_raise;
          m.addPointsSet(ctx, n, pts) | or_raise;
        } else {
          const auto pts =
              makePointsSet<3>(ctx, m.pointsSets3D, m.points3D, p) | or_raise;
          m.addPointsSet(ctx, n, pts) | or_raise;
        }
      }
    }  // end of addPointsSet
#endif /* MGIS_HAVE_TFEL */
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context used for profiling
     * \param[in] params: parameters
     *
     * The following parameters are expected:
     *
     * - `Parallel` (boolean): if true, a parallel computation is to be
     * performed. This value is assumed to be false by default.
     * - `MeshFileName` (string): mesh file.
     * - `MeshGenerator` (dictionary): parameters of the generator used to
     * build the mesh. This parameter is incompatible with `MeshFileName`.
     * The only supported generator is `CartesianMesh`, which expects the
     * following parameters:
     * - `SpaceDimension` (int): spatial dimension of the mesh. Allowed values
     * are 1, 2 and 3.
     * - `Lengths` (array): lengths of the mesh along each axis. The size of
     * the array shall be the space dimension and each value shall be strictly
     * positive.
     * - `CenterPosition` (array): position of the center of the mesh. The
     * size of the array shall be the space dimension.
     * - `NumberOfElements` (array): number of elements along each axis. The
     * size of the array shall be the space dimension and each value shall be
     * a strictly positive integer.
     * - `NumberOfUniformRefinements` (int): number of uniform refinements
     *   applied to the mesh
     * - `MeshReadMode` (string): how to read the mesh. Supported values are
     *   "FromScratch" and "Restart". This parameter requires `MeshFileName`
     *   to be defined.
     * - `GeneralVerbosityLevel` (int): with large positive numbers, expect more
     *   verbosity
     * - `Materials` (map): mapping between material identifiers and names
     * - `Boundaries` (map): mapping between boundary identifiers and names
     * - `Points` (map): points to be added to the mesh
     * - `PointsSets` (map): points sets to be added to the mesh
     */
    Implementation(mgis::Context& ctx, const Parameters& params) {
      CatchTimeSection(ctx, "Mesh::Constructor");
      auto or_raise = ctx.getThrowingFailureHandler();
      auto extractMap = [](const Parameters& parameters) {
        auto m = std::map<size_type, std::string>{};
        for (const auto& p : parameters) {
          m[get<int>(throwing, p.second)] = p.first;
        }
        return m;
      };
      auto validator =
          ParametersValidator{}
              .add(MeshDiscretization::getParametersList())
              .addIncompatibleParametersList(
                  std::vector<std::string>{MeshDiscretization::MeshFileName,
                                           MeshDiscretization::MeshGenerator},
                  ParametersValidator::AddArguments{.required = true});
      validator.addRequirements(MeshDiscretization::MeshReadMode,
                                {MeshDiscretization::MeshFileName});
      validator.validate(ctx, params) | or_raise;
      const auto parallel =
          get_if<bool>(throwing, params, MeshDiscretization::Parallel, false);
      const auto nrefinement = get_if<int>(
          throwing, params, MeshDiscretization::NumberOfUniformRefinements, 0);
      const auto mesh_mode = get_if<std::string>(
          throwing, params, MeshDiscretization::MeshReadMode, "FromScratch");
      if (parallel) {
#ifdef MFEM_USE_MPI
        const auto use_generator =
            ::mfem_mgis::contains(params, MeshDiscretization::MeshGenerator);
        size_type ref_level = 0;
        if ((!use_generator) && (mesh_mode == "Restart")) {
          const auto& mesh_file = get<std::string>(
              throwing, params, MeshDiscretization::MeshFileName);
          this->parallel_mesh = loadMeshParallel(may_throw, ctx, mesh_file);
        } else if ((!use_generator) && (mesh_mode != "FromScratch")) {
          raise("Wrong MeshReadMode value");
        } else {
          auto smesh = makeSequentialMesh(throwing, ctx, params);
          // Perform a uniform refinement on the sequential mesh if it doesn't
          // have enough elements. Assume that each subdomain should have at
          // leat 8 elements Not superior to nrefinement
          if (nrefinement > 0) {
            double numberOfProcs = double(mfem::Mpi::WorldSize());
            while ((double(smesh->GetNE()) / numberOfProcs) < 8 &&
                   ref_level < nrefinement) {
              smesh->UniformRefinement();
              ref_level++;
            }
          }
          this->parallel_mesh =
              std::make_shared<Mesh<true>>(MPI_COMM_WORLD, *smesh);
        }
        for (size_type i = ref_level; i < nrefinement; ++i) {
          CatchTimeSection(ctx, "Mesh::Run_ParUniformRefinement");
          this->parallel_mesh->UniformRefinement();
        }
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      } else {
        if (mesh_mode == "Restart") {
          raise(
              "Aborting. The option 'Restart' is not handled while running a "
              "sequential program");
        }
        this->sequential_mesh = makeSequentialMesh(throwing, ctx, params);
        for (size_type i = 0; i < nrefinement; ++i) {
          CatchTimeSection(ctx, "Mesh::Run_SeqUniformRefinement");
          this->sequential_mesh->UniformRefinement();
        }
      }
      // building the finite element collection
      // declaring materials and boundaries
      auto mnames = [&params,
                     extractMap]() -> std::map<size_type, std::string> {
        if (::mfem_mgis::contains(params, MeshDiscretization::Materials)) {
          return extractMap(
              get<Parameters>(throwing, params, MeshDiscretization::Materials));
        }
        return {};
      }();
      auto bnames = [&params,
                     extractMap]() -> std::map<size_type, std::string> {
        if (::mfem_mgis::contains(params, MeshDiscretization::Boundaries)) {
          return extractMap(get<Parameters>(throwing, params,
                                            MeshDiscretization::Boundaries));
        }
        return {};
      }();
      if (parallel) {
#ifdef MFEM_USE_MPI
        updateNamesFromAttributesSets<true>(throwing, mnames, bnames,
                                            *(this->parallel_mesh));
#else
        reportUnsupportedParallelComputations();
#endif
      } else {
        updateNamesFromAttributesSets<false>(throwing, mnames, bnames,
                                             *(this->sequential_mesh));
      }
      if (!mnames.empty()) {
        this->setMaterialsNames(ctx, mnames) | or_raise;
      }
      if (!bnames.empty()) {
        this->setBoundariesNames(ctx, bnames) | or_raise;
      }
      //
      if (::mfem_mgis::contains(params, MeshDiscretization::Points)) {
        addPoints(
            throwing, *this,
            get<Parameters>(throwing, params, MeshDiscretization::Points));
      }
      //
      if (::mfem_mgis::contains(params, MeshDiscretization::PointsSets)) {
        addPointsSets(
            throwing, *this,
            get<Parameters>(throwing, params, MeshDiscretization::PointsSets));
      }
    }  // end of Implementation

#ifdef MFEM_USE_MPI

    /*!
     * \brief constructor
     * \param[in] m: parallel mesh
     */
    Implementation(std::shared_ptr<Mesh<true>> m)
        : parallel_mesh(std::move(m)) {
      if (this->parallel_mesh.get() == nullptr) {
        raise("invalid mesh");
      }
    }  // end of Implementation

#else /* MFEM_USE_MPI */

    /*!
     * \brief constructor (not supported in sequential mode)
     */
    Implementation(std::shared_ptr<Mesh<true>>) {
      reportUnsupportedParallelComputations();
    }  // end of Implementation

#endif /* MFEM_USE_MPI */

    /*!
     * \brief constructor
     * \param[in] m: sequential mesh
     */
    Implementation(std::shared_ptr<Mesh<false>> m)
        : sequential_mesh(std::move(m)) {
      if (this->sequential_mesh.get() == nullptr) {
        raise("invalid mesh");
      }
    }  // end of Implementation

    /*!
     * \return if the given mesh is managed
     * \param[in] m: parallel mesh
     */
    bool manages(const Mesh<true>& m) const noexcept {
      if (!this->describesAParallelComputation()) {
        return false;
      }
#ifdef MFEM_USE_MPI
      if (this->parallel_mesh.get() == &m) {
        return true;
      }
      const auto* const sm = dynamic_cast<const SubMesh<true>*>(&m);
      if (sm == nullptr) {
        return false;
      }
      for (const auto& [l, ptr] : this->parallel_submeshes) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      for (const auto& [l, ptr] : this->parallel_submeshes_on_boundaries) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      return false;
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }  // end of manages

    /*!
     * \return if the given mesh is managed
     * \param[in] m: sequential mesh
     */
    bool manages(const Mesh<false>& m) const noexcept {
      if (this->describesAParallelComputation()) {
        return false;
      }
      if (this->sequential_mesh.get() == &m) {
        return true;
      }
      const auto* const sm = dynamic_cast<const SubMesh<false>*>(&m);
      if (sm == nullptr) {
        return false;
      }
      for (const auto& [l, ptr] : this->sequential_submeshes) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      for (const auto& [l, ptr] : this->sequential_submeshes_on_boundaries) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      return false;
    }  // end of manages
    template <bool parallel>
    std::optional<bool> contains(Context& ctx,
                                 const Mesh<parallel>& mesh,
                                 const LocationIdentifier& l) const noexcept {
      if (isInvalid(l)) {
        return ctx.registerErrorMessage("invalid location identifier");
      }
      if (!this->manages(mesh)) {
        return ctx.registerErrorMessage("given mesh is not managed");
      }
      const auto o_on_materials = this->isDefinedOnMaterials(ctx, mesh);
      if (isInvalid(o_on_materials)) {
        return {};
      }
      if (isValid(l.material_identifier)) {
        if (!(*o_on_materials)) {
          return false;
        }
        return mesh.attributes.Find(l.material_identifier->id) != -1;
      }
      if (*o_on_materials) {
        return mesh.bdr_attributes.Find(l.boundary_identifier->id) != -1;
      }
      return mesh.attributes.Find(l.boundary_identifier->id) != -1;
    }

    template <bool parallel>
    std::optional<bool> shallUseBoundaryElementsAPI(
        Context& ctx,
        const Mesh<parallel>& mesh,
        const LocationIdentifier& l) const noexcept {
      const auto oc = this->template contains<parallel>(ctx, mesh, l);
      if (isInvalid(oc)) {
        return {};
      }
      if (!(*oc)) {
        return ctx.registerErrorMessage(getLocationDescription(l) +
                                        " is not part of the given mesh");
      }
      const auto ob = this->isDefinedOnMaterials(ctx, mesh);
      if (isInvalid(ob)) {
        return {};
      }
      if (isValid(l.material_identifier)) {
        return false;
      }
      return *ob;
    }  // end of shallUseBoundaryElementsAPI

    template <bool parallel>
    std::optional<mfem::Array<size_type>> getElementsMapping(
        Context& ctx,
        const Mesh<parallel>& mesh,
        const LocationIdentifier& l) const noexcept {
      const auto oboundary_api =
          this->template shallUseBoundaryElementsAPI<parallel>(ctx, mesh, l);
      if (isInvalid(oboundary_api)) {
        return {};
      }
      const auto id = isValid(l.material_identifier)
                          ? l.material_identifier->id
                          : l.boundary_identifier->id;
      mfem::Array<size_type> elts;
      if (*oboundary_api) {
        for (size_type i = 0; i != mesh.GetNBE(); ++i) {
          if (mesh.GetBdrAttribute(i) == id) {
            elts.Append(i);
          }
        }
      } else {
        for (size_type i = 0; i != mesh.GetNE(); ++i) {
          if (mesh.GetAttribute(i) == id) {
            elts.Append(i);
          }
        }
      }
      return elts;
    }  // end of getElementsMapping

    template <bool parallel>
    std::optional<size_type> countElements(
        Context& ctx,
        const Mesh<parallel>& mesh,
        const LocationIdentifier& l) const noexcept {
      const auto oboundary_api =
          this->template shallUseBoundaryElementsAPI<parallel>(ctx, mesh, l);
      if (isInvalid(oboundary_api)) {
        return {};
      }
      const auto id = isValid(l.material_identifier)
                          ? l.material_identifier->id
                          : l.boundary_identifier->id;
      auto n = size_type{};
      if (*oboundary_api) {
        for (size_type i = 0; i != mesh.GetNBE(); ++i) {
          if (mesh.GetBdrAttribute(i) == id) {
            ++n;
          }
        }
      } else {
        for (size_type i = 0; i != mesh.GetNE(); ++i) {
          if (mesh.GetAttribute(i) == id) {
            ++n;
          }
        }
      }
      return n;
    }  // end of countElements

    // internal method that build the mapping on the local process
    // result shall be synchronized since errors may occur
    template <bool parallel>
    std::optional<ElementsMapping> buildLocalElementsMapping(
        Context& ctx,
        const Mesh<parallel>& m1,
        const Mesh<parallel>& m2,
        const LocationIdentifier& l) const noexcept {
      if ((!this->manages(m1)) || (!this->manages(m2))) {
        return ctx.registerErrorMessage("unmanaged mesh");
      }
      const auto ocontains = this->template contains<parallel>(ctx, m2, l);
      if (isInvalid(ocontains)) {
        return {};
      }
      if (!(*ocontains)) {
        return ctx.registerErrorMessage(this->getLocationDescription(l) +
                                        " is not part of the targeted mesh");
      }
      // return all the ancestors of the given mesh, including the given mesh
      auto getMeshFamilyTree = [](const Mesh<parallel>& m) {
        auto tree = std::vector<const Mesh<parallel>*>{};
        const auto* current = &m;
        while (current != nullptr) {
          tree.push_back(current);
          const auto* const ptr =
              dynamic_cast<const SubMesh<parallel>*>(current);
          current = ptr == nullptr ? nullptr : ptr->GetParent();
        }
        return tree;
      };
      // cut both trees to remove all common ancestors except the closest one
      auto cut = [](std::vector<const Mesh<parallel>*>& tree1,
                    std::vector<const Mesh<parallel>*>& tree2) {
        while ((tree1.size() > 1) && (tree2.size() > 1) &&
               (tree1[tree1.size() - 2] == tree2[tree2.size() - 2])) {
          tree1.pop_back();
          tree2.pop_back();
        }
      };
      // return true if a boundary element of a submesh and a boundary element
      // of its parent have the same vertices in the same order, i.e. if their
      // integration points are the same physical points
      auto have_same_vertices = [](const SubMesh<parallel>& s,
                                   const size_type sbe, const Mesh<parallel>& p,
                                   const size_type pbe) {
        mfem::Array<int> sv, pv;
        s.GetBdrElementVertices(sbe, sv);
        p.GetBdrElementVertices(pbe, pv);
        if (sv.Size() != pv.Size()) {
          return false;
        }
        const auto& vmap = s.GetParentVertexIDMap();
        for (int k = 0; k != sv.Size(); ++k) {
          if (vmap[sv[k]] != pv[k]) {
            return false;
          }
        }
        return true;
      };
      //
      auto tree1 = getMeshFamilyTree(m1);
      auto tree2 = getMeshFamilyTree(m2);
      //
      if (tree1.back() != tree2.back()) {
        mfem_mgis::abort("both tree shall end by the main mesh");
      }
      cut(tree1, tree2);
      //
      if (tree1.front() != &m1) {
        mfem_mgis::abort("internal error");
      }
      if (tree2.front() != &m2) {
        mfem_mgis::abort("internal error");
      }
      // check that the common ancestor is kept
      if (tree1.back() != tree2.back()) {
        mfem_mgis::abort("internal error");
      }
      // now we have to create the elements mapping from m1 to the top of its
      // tree
      auto omapping1 = this->template getElementsMapping<parallel>(ctx, m1, l);
      if (isInvalid(omapping1)) {
        return {};
      }
      auto mapping2 = *omapping1;
      auto p1 = tree1.begin();
      while (std::next(p1) != tree1.end()) {
        const auto* const sm = dynamic_cast<const SubMesh<parallel>*>(*p1);
        const auto use_parent_id_map = [&l, &sm] {
          if (sm->GetFrom() == SubMesh<parallel>::From::Boundary) {
            return true;
          }
          return isValid(l.material_identifier);
        }();
        if (use_parent_id_map) {
          const auto& map = sm->GetParentElementIDMap();
          for (size_type i = 0; i != mapping2.Size(); ++i) {
            mapping2[i] = map[mapping2[i]];
          }
        } else {
          // this is the tricky part. The submesh is build on materials, but we
          // are treating a boundary. In this case, the boundary in the submesh
          // can be smaller than the boundary in the parent
          const auto& parent = *(sm->GetParent());
          const auto on =
              this->template countElements<parallel>(ctx, parent, l);
          if (isInvalid(on)) {
            return {};
          }
          if (*on != omapping1->Size()) {
            return ctx.registerErrorMessage(
                this->getLocationDescription(l) +
                " is not entirely included in the submesh defined on "
                "materials");
          }
          const auto& faces_mapping = [&sm]() -> const mfem::Array<size_type>& {
            if (sm->Dimension() == 2) {
              return sm->GetParentEdgeIDMap();
            }
            return sm->GetParentFaceIDMap();
          }();
          const auto& parent_boundary_elts_mapping = parent.GetFaceToBdrElMap();
          for (size_type i = 0; i != mapping2.Size(); ++i) {
            // face id in submesh
            const auto f = sm->GetBdrElementFaceIndex(mapping2[i]);
            // face id in parent
            const auto f2 = faces_mapping[f];
            // retrieve the boundary element number
            const auto pbe = parent_boundary_elts_mapping[f2];
            if ((pbe == -1) ||
                (!have_same_vertices(*sm, mapping2[i], parent, pbe))) {
              return ctx.registerErrorMessage(
                  "the boundary elements of " +
                  this->getLocationDescription(l) +
                  " are not oriented as in the parent mesh");
            }
            mapping2[i] = pbe;
          }
        }
        ++p1;
      }
      // now we have to create the elements mapping from the top of its tree to
      // m2
      auto p2 = tree2.rbegin();
      while (std::next(p2) != tree2.rend()) {
        const auto* const sm =
            dynamic_cast<const SubMesh<parallel>*>(*(std::next(p2)));
        const auto use_parent_id_map = [&l, &sm] {
          if (sm->GetFrom() == SubMesh<parallel>::From::Boundary) {
            return true;
          }
          return isValid(l.material_identifier);
        }();
        if (use_parent_id_map) {
          for (size_type i = 0; i != mapping2.Size(); ++i) {
            const auto idx = sm->GetSubMeshElementFromParent(mapping2[i]);
            if (idx == -1) {
              return ctx.registerErrorMessage(
                  this->getLocationDescription(l) +
                  " is not entirely included in the targeted mesh");
            }
            mapping2[i] = idx;
          }
        } else {
          // this is the tricky part. The submesh is build on materials, but we
          // are treating a boundary. In this case, the boundary in the submesh
          // can be smaller than the boundary in the parent
          const auto& parent = *(sm->GetParent());
          const auto on = this->template countElements<parallel>(ctx, *sm, l);
          if (isInvalid(on)) {
            return {};
          }
          if (*on != omapping1->Size()) {
            return ctx.registerErrorMessage(
                this->getLocationDescription(l) +
                " is not entirely included in the submesh defined on "
                "materials");
          }
          const auto getSubMeshFaceFromParent = [&sm](const size_type f) {
            if (sm->Dimension() == 2) {
              return sm->GetSubMeshEdgeFromParent(f);
            }
            return sm->GetSubMeshFaceFromParent(f);
          };
          const auto& boundary_elts_mapping = sm->GetFaceToBdrElMap();
          for (size_type i = 0; i != mapping2.Size(); ++i) {
            // face id in the parent
            const auto f = parent.GetBdrElementFaceIndex(mapping2[i]);
            // face id in the child
            const auto f2 = getSubMeshFaceFromParent(f);
            if (f2 == -1) {
              return ctx.registerErrorMessage(
                  "error while computing mapping for " +
                  this->getLocationDescription(l));
            }
            const auto sbe = boundary_elts_mapping[f2];
            if ((sbe == -1) ||
                (!have_same_vertices(*sm, sbe, parent, mapping2[i]))) {
              return ctx.registerErrorMessage(
                  "the boundary elements of " +
                  this->getLocationDescription(l) +
                  " are not oriented as in the parent mesh");
            }
            mapping2[i] = sbe;
          }
        }
        ++p2;
      }
      return ElementsMapping{.from_indexes = std::move(*omapping1),
                             .to_indexes = std::move(mapping2)};
    }  // end of buildLocalElementsMapping

    template <bool parallel>
    std::optional<ElementsMapping> buildElementsMapping(
        Context& ctx,
        const Mesh<parallel>& m1,
        const Mesh<parallel>& m2,
        const LocationIdentifier& l) const noexcept {
      if constexpr (parallel) {
        auto om =
            this->template buildLocalElementsMapping<parallel>(ctx, m1, m2, l);
        const auto success = isTrueOnAllProcesses(m1.GetComm(), isValid(om));
        if (!success) {
          if (isValid(om)) {
            return ctx.registerErrorMessage("computing the mapping of " +
                                            this->getLocationDescription(l) +
                                            " failed on another process");
          }
          return {};
        }
        return om;
      } else {
        return this->template buildLocalElementsMapping<parallel>(ctx, m1, m2,
                                                                  l);
      }
    }  // end of buildElementsMapping

    template <bool parallel>
    OptionalReference<const ElementsMapping> getElementsMapping(
        Context& ctx,
        const Mesh<parallel>& m1,
        const Mesh<parallel>& m2,
        const LocationIdentifier& l) noexcept {
      using KeyType = ElementsMappingsKey<parallel>;
      if (isInvalid(l)) {
        return ctx.registerErrorMessage("invalid location identifier");
      }
      auto& elements_mappings =
          this->template getMemoizedElementsMappings<parallel>();
      const auto p = elements_mappings.find(l);
      if (p != elements_mappings.end()) {
        auto& m = p->second;
        const auto k1 = KeyType{&m1, &m2};
        const auto pm1 = m.find(k1);
        if (pm1 != m.end()) {
          return {&(pm1->second)};
        }
        // looking if the inverse mapping has already been built
        const auto k2 = KeyType{&m2, &m1};
        const auto pm2 = m.find(k2);
        if (pm2 != m.end()) {
          const auto pm =
              m.insert(
                   {k1,
                    ElementsMapping{.from_indexes = pm2->second.to_indexes,
                                    .to_indexes = pm2->second.from_indexes}})
                  .first;
          return {&(pm->second)};
        }
      }
      auto om = this->template buildElementsMapping<parallel>(ctx, m1, m2, l);
      if (isInvalid(om)) {
        return {};
      }
      const auto pm = elements_mappings[l]
                          .insert({KeyType{&m1, &m2}, std::move(*om)})
                          .first;
      return {&(pm->second)};
    }  // end of getElementsMapping

    /*!
     * \return if the given mesh is defined on (a subset of) the
     * materials of the main mesh.
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh
     *
     * \note this method fails if the given mesh is not managed
     */
    [[nodiscard]] std::optional<bool> isDefinedOnMaterials(
        Context& ctx, const Mesh<true>& m) const noexcept {
      if (!this->manages(m)) {
        return ctx.registerErrorMessage("given mesh is not managed");
      }
#ifdef MFEM_USE_MPI
      if (this->parallel_mesh.get() == &m) {
        return true;
      }
      const auto* const sm = dynamic_cast<const SubMesh<true>*>(&m);
      ctx.assertOrTerminate(sm != nullptr,
                            "given mesh is managed, not the main mesh "
                            "and is not a submesh");
      for (const auto& [l, ptr] : this->parallel_submeshes) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      return false;
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    /*!
     * \return if the given mesh is defined on (a subset of) the
     * materials of the main mesh.
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh
     *
     * \note this method fails if the given mesh is not managed
     */
    [[nodiscard]] std::optional<bool> isDefinedOnMaterials(
        Context& ctx, const Mesh<false>& m) const noexcept {
      if (!this->manages(m)) {
        return ctx.registerErrorMessage("given mesh is not managed");
      }
      if (this->sequential_mesh.get() == &m) {
        return true;
      }
      const auto* const sm = dynamic_cast<const SubMesh<false>*>(&m);
      ctx.assertOrTerminate(sm != nullptr,
                            "given mesh is managed, not the main mesh "
                            "and is not a submesh");
      for (const auto& [l, ptr] : this->sequential_submeshes) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      return false;
    }
    /*!
     * \return if the given mesh is defined on (a subset of) the
     * boundaries of the main mesh.
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh
     *
     * \note this method fails if the given mesh is not managed
     */
    [[nodiscard]] std::optional<bool> isDefinedOnBoundaries(
        Context& ctx, const Mesh<true>& m) const noexcept {
      if (!this->manages(m)) {
        return ctx.registerErrorMessage("given mesh is not managed");
      }
#ifdef MFEM_USE_MPI
      if (this->parallel_mesh.get() == &m) {
        return false;
      }
      const auto* const sm = dynamic_cast<const SubMesh<true>*>(&m);
      if (sm == nullptr) {
        return ctx.registerErrorMessage("given mesh is not a submesh");
      }
      for (const auto& [l, ptr] : this->parallel_submeshes_on_boundaries) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      return false;
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    /*!
     * \return if the given mesh is defined on (a subset of) the
     * boundaries of the main mesh.
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh
     *
     * \note this method fails if the given mesh is not managed
     */
    [[nodiscard]] std::optional<bool> isDefinedOnBoundaries(
        Context& ctx, const Mesh<false>& m) const noexcept {
      if (!this->manages(m)) {
        return ctx.registerErrorMessage("given mesh is not managed");
      }
      if (this->sequential_mesh.get() == &m) {
        return false;
      }
      const auto* const sm = dynamic_cast<const SubMesh<false>*>(&m);
      if (sm == nullptr) {
        return ctx.registerErrorMessage("given mesh is not a submesh");
      }
      for (const auto& [l, ptr] : this->sequential_submeshes_on_boundaries) {
        static_cast<void>(l);
        if (ptr.get() == sm) {
          return true;
        }
      }
      return false;
    }
    /*!
     * \return a mutable pointer to the mesh
     * \tparam parallel: whether to get the parallel mesh or not
     */
    template <bool parallel>
    std::shared_ptr<Mesh<parallel>> getMeshPointer() const {
      if constexpr (parallel) {
#ifdef MFEM_USE_MPI
        if (!this->parallel_mesh.get()) {
          reportInvalidParallelMesh();
        }
        return this->parallel_mesh;
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      } else {
        if (!this->sequential_mesh.get()) {
          reportInvalidSequentialMesh();
        }
        return this->sequential_mesh;
      }
    }  // end of getMeshPointer

    /*!
     * \return a mutable pointer to the mesh
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh
     */
    std::shared_ptr<Mesh<true>> getMeshPointer(Context& ctx,
                                               const Mesh<true>& m) const {
      if (!this->describesAParallelComputation()) {
        return ctx.registerErrorMessage(
            "can't get a parallel mesh pointer from a sequential mesh "
            "discretization");
      }
#ifdef MFEM_USE_MPI
      if (this->parallel_mesh.get() == &m) {
        return this->parallel_mesh;
      }
      const auto* const sm = dynamic_cast<const SubMesh<true>*>(&m);
      if (sm != nullptr) {
        for (const auto& [l, ptr] : this->parallel_submeshes) {
          static_cast<void>(l);
          if (ptr.get() == sm) {
            return ptr;
          }
        }
        for (const auto& [l, ptr] : this->parallel_submeshes_on_boundaries) {
          static_cast<void>(l);
          if (ptr.get() == sm) {
            return ptr;
          }
        }
      }
      return ctx.registerErrorMessage(
          "the given mesh is not managed by this mesh discretization");
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }  // end of manages

    /*!
     * \return a mutable pointer to the mesh
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh
     */
    std::shared_ptr<Mesh<false>> getMeshPointer(Context& ctx,
                                                const Mesh<false>& m) const {
      if (this->describesAParallelComputation()) {
        return ctx.registerErrorMessage(
            "can't get a sequential mesh pointer from a parallel mesh "
            "discretization");
      }
      if (this->sequential_mesh.get() == &m) {
        return this->sequential_mesh;
      }
      const auto* const sm = dynamic_cast<const SubMesh<false>*>(&m);
      if (sm != nullptr) {
        for (const auto& [l, ptr] : this->sequential_submeshes) {
          static_cast<void>(l);
          if (ptr.get() == sm) {
            return ptr;
          }
        }
        for (const auto& [l, ptr] : this->sequential_submeshes_on_boundaries) {
          static_cast<void>(l);
          if (ptr.get() == sm) {
            return ptr;
          }
        }
      }
      return ctx.registerErrorMessage(
          "the given mesh is not managed by this mesh discretization");
    }  // end of manages

    template <bool parallel>
    std::shared_ptr<SubMesh<parallel>> getSubMeshPointer(
        Context& ctx,
        const Parameter& p,
        const MeshDiscretization::Location l) noexcept {
      auto oids = [this, &ctx, &p, &l] {
        if (l == MeshDiscretization::Location::ON_BOUNDARIES) {
          return this->getBoundariesIdentifiers(ctx, p);
        }
        return this->getMaterialsIdentifiers(ctx, p);
      }();
      if (isInvalid(oids)) {
        return {};
      }
      if (oids->empty()) {
        return ctx.registerErrorMessage("empty list of identifiers");
      }
      AttributesList k(*oids);
      if constexpr (parallel) {
#ifdef MFEM_USE_MPI
        if (!this->describesAParallelComputation()) {
          return ctx.registerErrorMessage(
              "can't create a parallel sub mesh from a sequential mesh");
        }
        if (l == MeshDiscretization::Location::ON_MATERIALS) {
          if (static_cast<size_type>(oids->size()) ==
              this->parallel_mesh->attributes.Size()) {
            return ctx.registerErrorMessage(
                "can't create a parallel sub mesh on all materials");
          }
        }
        if (l == MeshDiscretization::Location::ON_BOUNDARIES) {
          const auto psm = this->parallel_submeshes_on_boundaries.find(k);
          if (psm != this->parallel_submeshes_on_boundaries.end()) {
            return psm->second;
          }
        } else {
          const auto psm = this->parallel_submeshes.find(k);
          if (psm != this->parallel_submeshes.end()) {
            return psm->second;
          }
        }
        mfem::Array<size_type> ids(oids->data(), oids->size());
        if (l == MeshDiscretization::Location::ON_BOUNDARIES) {
          auto ptr = make_shared<SubMesh<true>>(
              ctx,
              SubMesh<true>::CreateFromBoundary(*(this->parallel_mesh), ids));
          if (isInvalid(ptr)) {
            return {};
          }
          this->parallel_submeshes_on_boundaries.insert({k, ptr});
          return ptr;
        } else {
          auto ptr = make_shared<SubMesh<true>>(
              ctx,
              SubMesh<true>::CreateFromDomain(*(this->parallel_mesh), ids));
          if (isInvalid(ptr)) {
            return {};
          }
          this->parallel_submeshes.insert({k, ptr});
          return ptr;
        }
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      } else {
        if (this->describesAParallelComputation()) {
          return ctx.registerErrorMessage(
              "can't create a sequential sub mesh from a paralel mesh");
        }
        if (l == MeshDiscretization::Location::ON_MATERIALS) {
          if (static_cast<size_type>(oids->size()) ==
              this->sequential_mesh->attributes.Size()) {
            return ctx.registerErrorMessage(
                "can't create a sequential sub mesh on all materials");
          }
        }
        if (l == MeshDiscretization::Location::ON_BOUNDARIES) {
          const auto psm = this->sequential_submeshes_on_boundaries.find(k);
          if (psm != this->sequential_submeshes_on_boundaries.end()) {
            return psm->second;
          }
        } else {
          const auto psm = this->sequential_submeshes.find(k);
          if (psm != this->sequential_submeshes.end()) {
            return psm->second;
          }
        }
        mfem::Array<size_type> ids(oids->data(), oids->size());
        if (l == MeshDiscretization::Location::ON_BOUNDARIES) {
          auto ptr = make_shared<SubMesh<false>>(
              ctx, SubMesh<false>::CreateFromBoundary(*(this->sequential_mesh),
                                                      ids));
          if (isInvalid(ptr)) {
            return {};
          }
          this->sequential_submeshes_on_boundaries.insert({k, ptr});
          return ptr;
        } else {
          auto ptr = make_shared<SubMesh<false>>(
              ctx,
              SubMesh<false>::CreateFromDomain(*(this->sequential_mesh), ids));
          if (isInvalid(ptr)) {
            return {};
          }
          this->sequential_submeshes.insert({k, ptr});
          return ptr;
        }
      }
    }  // end of getSubMesh

    /*!
     * \brief return if this object is built to run parallel computations
     * \return true if parallel computations are described
     */
    [[nodiscard]] bool describesAParallelComputation() const noexcept {
#ifdef MFEM_USE_MPI
      return this->parallel_mesh.get() != nullptr;
#else  /* MFEM_USE_MPI */
      return false;
#endif /* MFEM_USE_MPI */
    }  // end of describesAParallelComputation

    /*!
     * \return the location identifier in the main mesh
     *
     * \param[in, out] ctx: execution context
     * \param[in] m: mesh
     * \param[in] id: attribute in the mesh
     */
    template <bool parallel>
    [[nodiscard]] std::optional<LocationIdentifier> getLocationIdentifier(
        Context& ctx,
        const Mesh<parallel>& m,
        const size_type id) const noexcept {
      if (!this->manages(m)) {
        return ctx.registerErrorMessage<std::optional<LocationIdentifier>>(
            "the given mesh is not managed by this discretization");
      }
      const auto ook = this->isDefinedOnMaterials(ctx, m);
      if (isInvalid(ook)) {
        return {};
      }
      if (*ook) {
        const auto& mids = getMaterialsAttributes(*this);
        if (mids.Find(id) == -1) {
          return ctx.registerErrorMessage<std::optional<LocationIdentifier>>(
              "the given attribute does not exist");
        }
        return LocationIdentifier{MaterialIdentifier{.id = id}};
      }
      const auto& bids = getBoundariesAttributes(*this);
      if (bids.Find(id) == -1) {
        return ctx.registerErrorMessage<std::optional<LocationIdentifier>>(
            "the given attribute does not exist");
      }
      return LocationIdentifier{BoundaryIdentifier{.id = id}};
    }  // end of getLocationIdentifier

    /*!
     * \brief set material names
     * \param[in, out] ctx: execution context
     * \param[in] ids: mapping between mesh identifiers and names
     * \return true on success, false on failure
     */
    [[nodiscard]] bool setMaterialsNames(
        Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
      return setMeshObjectNames(ctx, this->materials_names, ids,
                                getMaterialsAttributes(*this),
                                "setMaterialsNames", "material");
    }  // end of setMaterialsNames

    /*!
     * \brief set boundary names
     * \param[in, out] ctx: execution context
     * \param[in] ids: mapping between mesh identifiers and names
     * \return true on success, false on failure
     */
    [[nodiscard]] bool setBoundariesNames(
        Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
      return setMeshObjectNames(ctx, this->boundaries_names, ids,
                                getBoundariesAttributes(*this),
                                "setBoundariesNames", "boundary");
    }  // end of setBoundariesNames

    /*!
     * \brief return the material name associated with the given identifier
     * \param[in, out] ctx: execution context
     * \param[in] id: material identifier
     * \return the material name associated with the given identifier, if it is
     * defined. If the identifier exists but has no name, an empty string is
     * returned.
     * \note the method only fails if the material identifier is not defined in
     * the mesh
     */
    [[nodiscard]] std::optional<std::string> getMaterialName(
        Context& ctx, const size_type id) const noexcept {
      const auto& mids = getMaterialsAttributes(*this);
      if (mids.Find(id) == -1) {
        return ctx.registerErrorMessage(
            "no material id '" + std::to_string(id) + "' defined in the mesh");
      }
      const auto p = this->materials_names.find(id);
      if (p == this->materials_names.end()) {
        return std::string{};
      }
      return p->second;
    }  // end of getMaterialName

    /*!
     * \brief return the boundary name associated with the given identifier
     * \param[in, out] ctx: execution context
     * \param[in] id: boundary identifier
     * \return the boundary name associated with the given identifier, if it is
     * defined. If the identifier exists but has no name, an empty string is
     * returned.
     * \note the method only fails if the boundary identifier is not defined in
     * the mesh
     */
    [[nodiscard]] std::optional<std::string> getBoundaryName(
        Context& ctx, const size_type id) const noexcept {
      const auto& bids = getBoundariesAttributes(*this);
      if (bids.Find(id) == -1) {
        return ctx.registerErrorMessage(
            "no boundary id '" + std::to_string(id) + "' defined in the mesh");
      }
      const auto p = this->boundaries_names.find(id);
      if (p == this->boundaries_names.end()) {
        return std::string{};
      }
      return p->second;
    }  // end of getBoundaryName

    [[nodiscard]] std::string getLocationDescription(
        const LocationIdentifier& l) const noexcept {
      if (isInvalid(l)) {
        return "invalid location identifier";
      }
      if (isValid(l.material_identifier)) {
        const auto mid = l.material_identifier->id;
        const auto& mids = getMaterialsAttributes(*this);
        if (mids.Find(mid) == -1) {
          return "unknown material (" + std::to_string(mid) + ")";
        }
        const auto name = [this, mid] {
          const auto p = this->materials_names.find(mid);
          if (p == this->materials_names.end()) {
            return std::string{};
          }
          return p->second;
        }();
        if (!name.empty()) {
          return "material '" + name + "' (" + std::to_string(mid) + ")";
        }
        return "material (" + std::to_string(mid) + ")";
      }
      const auto bid = l.boundary_identifier->id;
      const auto& bids = getBoundariesAttributes(*this);
      if (bids.Find(bid) == -1) {
        return "unknown boundary (" + std::to_string(bid) + ")";
      }
      const auto name = [this, bid] {
        const auto p = this->boundaries_names.find(bid);
        if (p == this->boundaries_names.end()) {
          return std::string{};
        }
        return p->second;
      }();
      if (!name.empty()) {
        return "boundary '" + name + "' (" + std::to_string(bid) + ")";
      }
      return "boundary (" + std::to_string(bid) + ")";
    }  // end of getLocationDescription

    /*!
     * \brief return the list of materials identifiers described by the given
     * parameter.
     * \param[in, out] ctx: execution context
     * \param[in] p: parameter
     * \return the list of materials identifiers
     * \note The parameter may hold:
     * - an integer
     * - a string
     * - a vector of parameters which must be either strings or integers.
     * Integers are directly interpreted as materials identifiers.
     * Strings are interpreted as regular expressions which allow the selection
     * of materials by names.
     */
    [[nodiscard]] std::optional<std::vector<size_type>> getMaterialsIdentifiers(
        Context& ctx, const Parameter& p) const noexcept {
      return selectMeshObjectsIdentifiers(ctx, getMaterialsAttributes(*this),
                                          this->materials_names, p, "material",
                                          "getMaterialsIdentifiers");
    }  // end of getMaterialsIdentifiers

    /*!
     * \brief return the list of boundaries identifiers described by the given
     * parameter.
     * \param[in, out] ctx: execution context
     * \param[in] p: parameter
     * \return the list of boundaries identifiers
     * \note The parameter may hold:
     * - an integer
     * - a string
     * - a vector of parameters which must be either strings or integers.
     * Integers are directly interpreted as boundaries identifiers.
     * Strings are interpreted as regular expressions which allow the selection
     * of boundaries by names.
     */
    [[nodiscard]] std::optional<std::vector<size_type>>
    getBoundariesIdentifiers(Context& ctx, const Parameter& p) const noexcept {
      return selectMeshObjectsIdentifiers(ctx, getBoundariesAttributes(*this),
                                          this->boundaries_names, p, "boundary",
                                          "getBoundariesIdentifiers");
    }  // end of getBoundariesIdentifiers

    /*!
     * \brief return the material identifier described by the given parameter.
     * \param[in, out] ctx: execution context
     * \param[in] p: parameter
     * \return the material identifier
     * \note The parameter may hold an integer or a string.
     */
    [[nodiscard]] std::optional<size_type> getMaterialIdentifier(
        Context& ctx, const Parameter& p) const noexcept {
      if (is<size_type>(p)) {
        const auto id = get<size_type>(throwing, p);
        const auto ids = getMaterialsAttributes(*this);
        if (ids.Find(id) == -1) {
          return ctx.registerErrorMessage(
              "getMaterialIdentifier: "
              "no material id for identifier '" +
              std::to_string(id) + "'");
        }
        return id;
      }
      if (!is<std::string>(p)) {
        return ctx.registerErrorMessage(
            "getMaterialIdentifier: invalid parameter type");
      }
      const auto& n = get<std::string>(throwing, p);
      for (const auto& [id, name] : this->materials_names) {
        if (name == n) {
          return id;
        }
      }
      return ctx.registerErrorMessage(
          "getMaterialIdentifier: no material named '" + n + "'");
    }  // end of getMaterialIdentifier

    /*!
     * \brief return the boundary identifier described by the given parameter.
     * \param[in, out] ctx: execution context
     * \param[in] p: parameter
     * \return the boundary identifier
     * \note The parameter may hold an integer or a string.
     */
    [[nodiscard]] std::optional<size_type> getBoundaryIdentifier(
        Context& ctx, const Parameter& p) const noexcept {
      if (is<size_type>(p)) {
        const auto id = get<size_type>(throwing, p);
        const auto ids = getBoundariesAttributes(*this);
        if (ids.Find(id) == -1) {
          return ctx.registerErrorMessage(
              "getBoundaryIdentifier: "
              "no boundary id associated with identifier '" +
              std::to_string(id) + "'");
        }
        return id;
      }
      if (!is<std::string>(p)) {
        return ctx.registerErrorMessage(
            "getBoundaryIdentifier: invalid parameter type");
      }
      const auto& n = get<std::string>(throwing, p);
      for (const auto& [id, name] : this->boundaries_names) {
        if (name == n) {
          return id;
        }
      }
      return ctx.registerErrorMessage(
          "getBoundaryIdentifier: no boundary named '" + n + "'");
    }  // end of getBoundaryIdentifier

    /*!
     * \brief return the names of the materials (and their mapping with their
     * identifiers)
     * \return the mapping between material identifiers and names
     */
    [[nodiscard]] std::map<size_type, std::string> getMaterialsNames()
        const noexcept {
      return this->materials_names;
    }  // end of getMaterialsNames

    /*!
     * \brief return the names of the boundaries (and their mapping with their
     * identifiers)
     * \return the mapping between boundary identifiers and names
     */
    [[nodiscard]] std::map<size_type, std::string> getBoundariesNames()
        const noexcept {
      return this->boundaries_names;
    }  // end of getBoundariesNames

#ifdef MGIS_HAVE_TFEL

    /*!
     * \brief check that a name is not already used by a mesh object
     * \param[in, out] ctx: execution context
     * \param[in] n: name to be checked
     * \return true on success, false on failure
     * \note the name shall not be empty and shall not conflict with the name
     * of a point, a points set, a material, a boundary or a rigid body
     */
    [[nodiscard]] bool checkNameAvailability(
        Context& ctx, std::string_view n) const noexcept {
      if (n.empty()) {
        return ctx.registerErrorMessage("empty name");
      }
      const auto report = [&ctx, n](const std::string_view t) noexcept {
        return ctx.registerErrorMessage("the name '" + std::string{n} +
                                        "' is already used by a " +
                                        std::string{t});
      };
      if (this->points2D.contains(n)) {
        return report("point");
      }
      if (this->points3D.contains(n)) {
        return report("point");
      }
      if (this->pointsSets2D.contains(n)) {
        return report("points set");
      }
      if (this->pointsSets3D.contains(n)) {
        return report("points set");
      }
      for (const auto& [id, name] : this->materials_names) {
        static_cast<void>(id);
        if (name == n) {
          return report("material");
        }
      }
      for (const auto& [id, name] : this->boundaries_names) {
        static_cast<void>(id);
        if (name == n) {
          return report("boundary");
        }
      }
      if (this->rigid_bodies.contains(n)) {
        return report("rigid body");
      }
      return true;
    }  // end of checkNameAvailability

    /*!
     * \brief return the registered points in 2D
     * \param[in, out] ctx: execution context
     * \return the registered 2D points
     */
    [[nodiscard]] OptionalReference<
        const std::map<std::string, Point<2>, std::less<>>>
    getPoints2D(Context& ctx) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 2) {
        return ctx.registerErrorMessage("can't return 2D points from a " +
                                        std::to_string(d) + "D mesh");
      }
      return {&(this->points2D)};
    }  // end of getPoints2D

    /*!
     * \brief return the registered points in 3D
     * \param[in, out] ctx: execution context
     * \return the registered 3D points
     */
    [[nodiscard]] OptionalReference<
        const std::map<std::string, Point<3>, std::less<>>>
    getPoints3D(Context& ctx) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 3) {
        return ctx.registerErrorMessage("can't return 3D points from a " +
                                        std::to_string(d) + "D mesh");
      }
      return {&(this->points3D)};
    }  // end of getPoints3D

    /*!
     * \brief return the registered points sets in 2D
     * \param[in, out] ctx: execution context
     * \return the registered 2D points sets
     */
    [[nodiscard]] OptionalReference<
        const std::map<std::string, std::vector<Point<2>>, std::less<>>>
    getPointsSets2D(Context& ctx) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 2) {
        return ctx.registerErrorMessage("can't return 2D points sets from a " +
                                        std::to_string(d) + "D mesh");
      }
      return {&(this->pointsSets2D)};
    }  // end of getPointsSets2D

    /*!
     * \brief return the registered points sets in 3D
     * \param[in, out] ctx: execution context
     * \return the registered 3D points sets
     */
    [[nodiscard]] OptionalReference<
        const std::map<std::string, std::vector<Point<3>>, std::less<>>>
    getPointsSets3D(Context& ctx) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 3) {
        return ctx.registerErrorMessage("can't return 3D points sets from a " +
                                        std::to_string(d) + "D mesh");
      }
      return {&(this->pointsSets3D)};
    }  // end of getPointsSets3D

    /*!
     * \brief add a 2D point
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the point
     * \param[in] pt: coordinates of the point
     * \return true on success, false on failure
     */
    [[nodiscard]] bool addPoint(Context& ctx,
                                std::string_view n,
                                const Point<2>& pt) noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 2) {
        return ctx.registerErrorMessage("can't add a 2D point to a " +
                                        std::to_string(d) + "D mesh");
      }
      if (!this->checkNameAvailability(ctx, n)) {
        return false;
      }
      this->points2D.insert(std::pair<std::string, Point<2>>{n, pt});
      return true;
    }  // end of addPoint

    /*!
     * \brief add a 3D point
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the point
     * \param[in] pt: coordinates of the point
     * \return true on success, false on failure
     */
    [[nodiscard]] bool addPoint(Context& ctx,
                                std::string_view n,
                                const Point<3>& pt) noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 3) {
        return ctx.registerErrorMessage("can't add a 3D point to a " +
                                        std::to_string(d) + "D mesh");
      }
      if (!this->checkNameAvailability(ctx, n)) {
        return false;
      }
      this->points3D.insert(std::pair<std::string, Point<3>>{n, pt});
      return true;
    }  // end of addPoint

    /*!
     * \brief return the 2D point with the given name
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the point
     * \return the point with the given name
     */
    [[nodiscard]] std::optional<Point<2>> getPoint2D(
        Context& ctx, std::string_view n) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 2) {
        return ctx.registerErrorMessage("can't return a 2D point from a " +
                                        std::to_string(d) + "D mesh");
      }
      const auto p = this->points2D.find(n);
      if (p == this->points2D.end()) {
        return ctx.registerErrorMessage("no point named '" + std::string{n} +
                                        "' declared");
      }
      return p->second;
    }  // end of getPoint2D

    /*!
     * \brief return the 3D point with the given name
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the point
     * \return the point with the given name
     */
    [[nodiscard]] std::optional<Point<3>> getPoint3D(
        Context& ctx, std::string_view n) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 3) {
        return ctx.registerErrorMessage("can't return a 3D point from a " +
                                        std::to_string(d) + "D mesh");
      }
      const auto p = this->points3D.find(n);
      if (p == this->points3D.end()) {
        return ctx.registerErrorMessage("no point named '" + std::string{n} +
                                        "' declared");
      }
      return p->second;
    }  // end of getPoint3D

    /*!
     * \brief add a 2D points set
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the point set
     * \param[in] pts: list of points
     * \return true on success, false on failure
     */
    [[nodiscard]] bool addPointsSet(Context& ctx,
                                    std::string_view n,
                                    const std::vector<Point<2>>& pts) noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 2) {
        return ctx.registerErrorMessage("can't add a 2D points set to a " +
                                        std::to_string(d) + "D mesh");
      }
      if (!this->checkNameAvailability(ctx, n)) {
        return false;
      }
      this->pointsSets2D.insert(
          std::pair<std::string, std::vector<Point<2>>>{n, pts});
      return true;
    }  // end of addPointsSet

    /*!
     * \brief add a 3D points set
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the point set
     * \param[in] pts: list of points
     * \return true on success, false on failure
     */
    [[nodiscard]] bool addPointsSet(Context& ctx,
                                    std::string_view n,
                                    const std::vector<Point<3>>& pts) noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 3) {
        return ctx.registerErrorMessage("can't add a 3D points set to a " +
                                        std::to_string(d) + "D mesh");
      }
      if (!this->checkNameAvailability(ctx, n)) {
        return false;
      }
      this->pointsSets3D.insert(
          std::pair<std::string, std::vector<Point<3>>>{n, pts});
      return true;
    }  // end of addPointsSet

    /*!
     * \brief return the 2D points set with the given name
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the points set
     * \return the points set with the given name
     */
    [[nodiscard]] OptionalReference<const std::vector<Point<2>>> getPointsSet2D(
        Context& ctx, std::string_view n) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 2) {
        return ctx.registerErrorMessage("can't return a 2D points set from a " +
                                        std::to_string(d) + "D mesh");
      }
      const auto p = this->pointsSets2D.find(n);
      if (p == this->pointsSets2D.end()) {
        return ctx.registerErrorMessage("no points set named '" +
                                        std::string{n} + "' declared");
      }
      return {&(p->second)};
    }  // end of getPointsSet2D

    /*!
     * \brief return the 3D points set with the given name
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the points set
     * \return the points set with the given name
     */
    [[nodiscard]] OptionalReference<const std::vector<Point<3>>> getPointsSet3D(
        Context& ctx, std::string_view n) const noexcept {
      const auto d = getSpaceDimension(*this);
      if (d != 3) {
        return ctx.registerErrorMessage("can't return a 3D points set from a " +
                                        std::to_string(d) + "D mesh");
      }
      const auto p = this->pointsSets3D.find(n);
      if (p == this->pointsSets3D.end()) {
        return ctx.registerErrorMessage("no points set named '" +
                                        std::string{n} + "' declared");
      }
      return {&(p->second)};
    }  // end of getPointsSet3D

    /*!
     * \brief add a rigid body
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the rigid body
     * \param[in] b: the rigid body
     * \return true on success, false on failure
     */
    [[nodiscard]] bool addRigidBody(Context& ctx,
                                    std::string_view n,
                                    const RigidBodyHandle& b) noexcept {
      if (!this->checkNameAvailability(ctx, n)) {
        return false;
      }
      const auto d = getSpaceDimension(*this);
      if (b.dimension() != d) {
        return ctx.registerErrorMessage(
            "can't add a " + std::to_string(b.dimension()) +
            "D rigid body to a " + std::to_string(d) + "D mesh");
      }
      this->rigid_bodies.insert(
          std::pair<std::string, RigidBodyHandle>{std::string{n}, b});
      return true;
    }  // end of addRigidBody

    /*!
     * \brief add a rigid body built by the RigidBodyFactory
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the rigid body
     * \param[in] params: parameters used to build the rigid body
     * \return true on success, false on failure
     */
    [[nodiscard]] bool addRigidBody(Context& ctx,
                                    std::string_view n,
                                    const Parameters& params) noexcept {
      if (!this->checkNameAvailability(ctx, n)) {
        return false;
      }
      const auto ofa = extractFactoryArgument(ctx, params);
      if (isInvalid(ofa)) {
        return false;
      }
      const auto& [type, body_params] = *ofa;
      auto handle = RigidBodyFactory::get().generate(ctx, type, body_params);
      if (isInvalid(handle)) {
        return ctx.registerErrorMessage(
            "failed to build the rigid body named '" + std::string{n} + "'");
      }
      const auto d = getSpaceDimension(*this);
      if (handle->dimension() != d) {
        return ctx.registerErrorMessage(
            "can't add a " + std::to_string(handle->dimension()) +
            "D rigid body to a " + std::to_string(d) + "D mesh");
      }
      this->rigid_bodies.insert(std::pair<std::string, RigidBodyHandle>{
          std::string{n}, std::move(*handle)});
      return true;
    }  // end of addRigidBody

    /*!
     * \brief return the rigid body with the given name
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the rigid body
     * \return a handle over the rigid body with the given name
     */
    [[nodiscard]] std::optional<RigidBodyHandle> getRigidBody(
        Context& ctx, std::string_view n) const noexcept {
      const auto p = this->rigid_bodies.find(n);
      if (p == this->rigid_bodies.end()) {
        return ctx.registerErrorMessage("no rigid body named '" +
                                        std::string{n} + "' declared");
      }
      return p->second;
    }  // end of getRigidBody

#endif /* MGIS_HAVE_TFEL */

    template <bool parallel>
    const std::map<AttributesList, std::shared_ptr<SubMesh<parallel>>>&
    getSubMeshesOnMaterials() const noexcept {
      if constexpr (parallel) {
#ifdef MFEM_USE_MPI
        return this->parallel_submeshes;
#else /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();

#endif /* MFEM_USE_MPI */
      } else {
        return this->sequential_submeshes;
      }
    }  // end of getSubMeshesOnMaterials

    template <bool parallel>
    const std::map<AttributesList, std::shared_ptr<SubMesh<parallel>>>&
    getSubMeshesOnBoundaries() const noexcept {
      if constexpr (parallel) {
#ifdef MFEM_USE_MPI
        return this->parallel_submeshes_on_boundaries;
#else /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();

#endif /* MFEM_USE_MPI */
      } else {
        return this->sequential_submeshes_on_boundaries;
      }
    }  // end of getSubMeshesOnBoundaries

    ~Implementation() = default;

   private:
    //! \brief a simple alias used to index elements mappings
    template <bool parallel>
    using ElementsMappingsKey =
        std::pair<const Mesh<parallel>*, const Mesh<parallel>*>;
    /*!
     * \brief an helper function returning the sequential or parallel
     * storage of elements mappings that were previously built
     *
     * \tparam parallel: boolean stating whether the parallel or sequential
     * mappings are requested.
     */
    template <bool parallel>
    std::map<LocationIdentifier,
             std::map<ElementsMappingsKey<parallel>, ElementsMapping>>&
    getMemoizedElementsMappings() noexcept {
      if constexpr (parallel) {
#ifdef MFEM_USE_MPI
        return this->parallel_elements_mappings;
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      } else {
        return this->sequential_elements_mappings;
      }
    }  // end of getMemoizedElementsMappings

#ifdef MFEM_USE_MPI
    //! \brief parallel mesh
    std::shared_ptr<Mesh<true>> parallel_mesh;
    //! \brief parallel submeshes on materials
    std::map<AttributesList, std::shared_ptr<SubMesh<true>>> parallel_submeshes;
    //! \brief parallel submeshes on boundaries
    std::map<AttributesList, std::shared_ptr<SubMesh<true>>>
        parallel_submeshes_on_boundaries;
    /*!
     * \brief list of mappings between the elements associated with the same
     * location in two distinct meshes
     */
    std::map<LocationIdentifier,
             std::map<ElementsMappingsKey<true>, ElementsMapping>>
        parallel_elements_mappings;
#endif /* MFEM_USE_MPI */
    //! \brief sequential mesh
    std::shared_ptr<Mesh<false>> sequential_mesh;
    //! \brief sequential submeshes on materials
    std::map<AttributesList, std::shared_ptr<SubMesh<false>>>
        sequential_submeshes;
    //! \brief sequential submeshes on boundaries
    std::map<AttributesList, std::shared_ptr<SubMesh<false>>>
        sequential_submeshes_on_boundaries;
    //! \brief mapping between materials identifiers and names
    std::map<size_type, std::string> materials_names;
    //! \brief mapping between boundaries identifiers and names
    std::map<size_type, std::string> boundaries_names;
    /*!
     * \brief list of mappings between the elements associated with the same
     * location in two distinct meshes
     */
    std::map<LocationIdentifier,
             std::map<ElementsMappingsKey<false>, ElementsMapping>>
        sequential_elements_mappings;
#ifdef MGIS_HAVE_TFEL
    //! \brief points declared by the user, only valid for a 2D mesh
    std::map<std::string, Point<2>, std::less<>> points2D;
    //! \brief points declared by the user, only valid for a 3D mesh
    std::map<std::string, Point<3>, std::less<>> points3D;
    //! \brief points sets declared by the user, only valid for a 2D mesh
    std::map<std::string, std::vector<Point<2>>, std::less<>> pointsSets2D;
    //! \brief points sets declared by the user, only valid for a 3D mesh
    std::map<std::string, std::vector<Point<3>>, std::less<>> pointsSets3D;
    //! \brief rigid bodies declared by the user, keyed by name
    std::map<std::string, RigidBodyHandle, std::less<>> rigid_bodies;
#endif /* MGIS_HAVE_TFEL */
  };

  std::vector<std::string> MeshDiscretization::getParametersList() noexcept {
    return {MeshDiscretization::Parallel,
            MeshDiscretization::MeshFileName,
            MeshDiscretization::MeshGenerator,
            MeshDiscretization::MeshReadMode,
            MeshDiscretization::NumberOfUniformRefinements,
            MeshDiscretization::Materials,
            MeshDiscretization::Boundaries,
            MeshDiscretization::Points,
            MeshDiscretization::PointsSets,
            MeshDiscretization::GeneralVerbosityLevel};
  }  // end of getParametersList

  MeshDiscretization::MeshDiscretization(mgis::Context& ctx,
                                         const Parameters& params)
      : pimpl(std::make_unique<Implementation>(ctx, params)) {
  }  // end of MeshDiscretization

  MeshDiscretization::MeshDiscretization(std::shared_ptr<Mesh<true>> m)
      : pimpl(std::make_unique<Implementation>(m)) {
  }  // end of MeshDiscretization

  MeshDiscretization::MeshDiscretization(std::shared_ptr<Mesh<false>> m)
      : pimpl(std::make_unique<Implementation>(m)) {
  }  // end of MeshDiscretization

  MeshDiscretization::MeshDiscretization(MeshDiscretization&&) noexcept =
      default;

  MeshDiscretization::MeshDiscretization(const MeshDiscretization&) noexcept =
      default;

  bool MeshDiscretization::manages(const Mesh<true>& m) const noexcept {
    return this->pimpl->manages(m);
  }  // end of manages

  bool MeshDiscretization::manages(const Mesh<false>& m) const noexcept {
    return this->pimpl->manages(m);
  }  // end of manages

  std::optional<bool> MeshDiscretization::isDefinedOnMaterials(
      Context& ctx, const Mesh<true>& m) const noexcept {
    return this->pimpl->isDefinedOnMaterials(ctx, m);
  }  // end of isDefinedOnMaterials

  std::optional<bool> MeshDiscretization::isDefinedOnMaterials(
      Context& ctx, const Mesh<false>& m) const noexcept {
    return this->pimpl->isDefinedOnMaterials(ctx, m);
  }  // end of isDefinedOnMaterials

  std::optional<bool> MeshDiscretization::isDefinedOnBoundaries(
      Context& ctx, const Mesh<true>& m) const noexcept {
    return this->pimpl->isDefinedOnBoundaries(ctx, m);
  }  // end of isDefinedOnBoundaries

  std::optional<bool> MeshDiscretization::isDefinedOnBoundaries(
      Context& ctx, const Mesh<false>& m) const noexcept {
    return this->pimpl->isDefinedOnBoundaries(ctx, m);
  }  // end of isDefinedOnBoundaries

  std::optional<bool> MeshDiscretization::shallUseBoundaryElementsAPI(
      Context& ctx,
      const Mesh<true>& m,
      const LocationIdentifier& l) const noexcept {
#ifdef MFEM_USE_MPI
    return this->pimpl->shallUseBoundaryElementsAPI<true>(ctx, m, l);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of shallUseBoundaryElementsAPI

  std::optional<bool> MeshDiscretization::shallUseBoundaryElementsAPI(
      Context& ctx,
      const Mesh<false>& m,
      const LocationIdentifier& l) const noexcept {
    return this->pimpl->shallUseBoundaryElementsAPI<false>(ctx, m, l);
  }  // end of shallUseBoundaryElementsAPI

  std::optional<bool> MeshDiscretization::contains(
      Context& ctx,
      const Mesh<true>& mesh,
      const LocationIdentifier& l) const noexcept {
#ifdef MFEM_USE_MPI
    return this->pimpl->contains<true>(ctx, mesh, l);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of contains

  std::optional<bool> MeshDiscretization::contains(
      Context& ctx,
      const Mesh<false>& mesh,
      const LocationIdentifier& l) const noexcept {
    return this->pimpl->contains<false>(ctx, mesh, l);
  }  // end of contains

  OptionalReference<const ElementsMapping>
  MeshDiscretization::getElementsMapping(
      Context& ctx,
      const Mesh<true>& from,
      const Mesh<true>& to,
      const LocationIdentifier& l) const noexcept {
#ifdef MFEM_USE_MPI
    return this->pimpl->getElementsMapping<true>(ctx, from, to, l);
#else  /* MFEM_USE_MPI */
    reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
  }    // end of getElementsMapping

  OptionalReference<const ElementsMapping>
  MeshDiscretization::getElementsMapping(
      Context& ctx,
      const Mesh<false>& from,
      const Mesh<false>& to,
      const LocationIdentifier& l) const noexcept {
    return this->pimpl->getElementsMapping<false>(ctx, from, to, l);
  }  // end of getElementsMapping

  std::shared_ptr<Mesh<true>>
  MeshDiscretization::getMutableParallelMeshPointer() const noexcept {
    return this->pimpl->getMeshPointer<true>();
  }  // end of getMutableSequentialMeshPointer

  std::shared_ptr<Mesh<false>>
  MeshDiscretization::getMutableSequentialMeshPointer() const noexcept {
    return this->pimpl->getMeshPointer<false>();
  }  // end of getMutableSequentialMeshPointer

  std::shared_ptr<const Mesh<true>> MeshDiscretization::getParallelMeshPointer()
      const noexcept {
    return this->pimpl->getMeshPointer<true>();
  }  // end of getParallelMeshPointer

  std::shared_ptr<const Mesh<false>>
  MeshDiscretization::getSequentialMeshPointer() const noexcept {
    return this->pimpl->getMeshPointer<false>();
  }  // end of getSequentialMeshPointer

  std::shared_ptr<Mesh<true>> MeshDiscretization::getMutableParallelMeshPointer(
      Context& ctx, const Mesh<true>& m) const noexcept {
    return this->pimpl->getMeshPointer(ctx, m);
  }  // end of getMutableParallelMeshPointer

  std::shared_ptr<Mesh<false>>
  MeshDiscretization::getMutableSequentialMeshPointer(
      Context& ctx, const Mesh<false>& m) const noexcept {
    return this->pimpl->getMeshPointer(ctx, m);
  }  // end of getMutableParallelMeshPointer

  std::shared_ptr<const Mesh<true>> MeshDiscretization::getParallelMeshPointer(
      Context& ctx, const Mesh<true>& m) const noexcept {
    return this->pimpl->getMeshPointer(ctx, m);
  }  // end of getMutableParallelMeshPointer

  std::shared_ptr<const Mesh<false>>
  MeshDiscretization::getSequentialMeshPointer(
      Context& ctx, const Mesh<false>& m) const noexcept {
    return this->pimpl->getMeshPointer(ctx, m);
  }  // end of getMutableParallelMeshPointer

  std::shared_ptr<SubMesh<true>>
  MeshDiscretization::getParallelMutableSubMeshPointer(
      Context& ctx, const Parameter& p, const Location l) const noexcept {
    return this->pimpl->getSubMeshPointer<true>(ctx, p, l);
  }  // end of getParallelMutableSubMeshReference

  std::shared_ptr<const SubMesh<true>>
  MeshDiscretization::getParallelSubMeshPointer(
      Context& ctx, const Parameter& p, const Location l) const noexcept {
    return this->pimpl->getSubMeshPointer<true>(ctx, p, l);
  }  // end of getParallelSubMesh

  std::shared_ptr<SubMesh<false>>
  MeshDiscretization::getSequentialMutableSubMeshPointer(
      Context& ctx, const Parameter& p, const Location l) const noexcept {
    return this->pimpl->getSubMeshPointer<false>(ctx, p, l);
  }  // end of getSequentialMutableSubMeshReference

  std::shared_ptr<const SubMesh<false>>
  MeshDiscretization::getSequentialSubMeshPointer(
      Context& ctx, const Parameter& p, const Location l) const noexcept {
    return this->pimpl->getSubMeshPointer<false>(ctx, p, l);
  }  // end of getSequentialSubMesh

  bool MeshDiscretization::describesAParallelComputation() const noexcept {
    return this->pimpl->describesAParallelComputation();
  }  // end of describesAParallelComputation

#ifdef MFEM_USE_MPI
  std::optional<LocationIdentifier> MeshDiscretization::getLocationIdentifier(
      Context& ctx, const Mesh<true>& m, const size_type id) const noexcept {
    return this->pimpl->getLocationIdentifier<true>(ctx, m, id);
  }    // end of getLocationIdentifier
#endif /* MFEM_USE_MPI */

  std::optional<LocationIdentifier> MeshDiscretization::getLocationIdentifier(
      Context& ctx, const Mesh<false>& m, const size_type id) const noexcept {
    return this->pimpl->getLocationIdentifier<false>(ctx, m, id);
  }  // end of getLocationIdentifier

  bool MeshDiscretization::setMaterialsNames(
      Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
    return this->pimpl->setMaterialsNames(ctx, ids);
  }  // end of setMaterialsNames

  bool MeshDiscretization::setBoundariesNames(
      Context& ctx, const std::map<size_type, std::string>& ids) noexcept {
    return this->pimpl->setBoundariesNames(ctx, ids);
  }  // end of setBoundariesNames

  std::optional<std::string> MeshDiscretization::getMaterialName(
      Context& ctx, const size_type id) const noexcept {
    return this->pimpl->getMaterialName(ctx, id);
  }  // end of getMaterialName

  std::optional<std::string> MeshDiscretization::getBoundaryName(
      Context& ctx, const size_type id) const noexcept {
    return this->pimpl->getBoundaryName(ctx, id);
  }  // end of getBoundaryName

  std::optional<std::string> MeshDiscretization::getLocationName(
      Context& ctx, const LocationIdentifier& id) const noexcept {
    if (isInvalid(id)) {
      return ctx.registerErrorMessage("invalid location identifier");
    }
    if (id.material_identifier.has_value()) {
      return this->getMaterialName(ctx, id.material_identifier->id);
    }
    return this->getBoundaryName(ctx, id.boundary_identifier->id);
  }  // end of getLocationName

  std::string MeshDiscretization::getLocationDescription(
      const LocationIdentifier& l) const noexcept {
    return pimpl->getLocationDescription(l);
  }  // end of getLocationDescription

  std::optional<std::vector<size_type>>
  MeshDiscretization::getMaterialsIdentifiers(
      Context& ctx, const Parameter& p) const noexcept {
    return this->pimpl->getMaterialsIdentifiers(ctx, p);
  }  // end of getMaterialsIdentifiers

  std::optional<std::vector<size_type>>
  MeshDiscretization::getBoundariesIdentifiers(
      Context& ctx, const Parameter& p) const noexcept {
    return this->pimpl->getBoundariesIdentifiers(ctx, p);
  }  // end of getBoundariesIdentifiers

  std::optional<size_type> MeshDiscretization::getMaterialIdentifier(
      Context& ctx, const Parameter& p) const noexcept {
    return this->pimpl->getMaterialIdentifier(ctx, p);
  }  // end of getMaterialIdentifier

  std::optional<size_type> MeshDiscretization::getBoundaryIdentifier(
      Context& ctx, const Parameter& p) const noexcept {
    return this->pimpl->getBoundaryIdentifier(ctx, p);
  }  // end of getBoundaryIdentifier

  std::map<size_type, std::string> MeshDiscretization::getMaterialsNames()
      const noexcept {
    return this->pimpl->getMaterialsNames();
  }  // end of getMaterialsNames

  std::map<size_type, std::string> MeshDiscretization::getBoundariesNames()
      const noexcept {
    return this->pimpl->getBoundariesNames();
  }  // end of getBoundariesNames

#ifdef MGIS_HAVE_TFEL

  OptionalReference<const std::map<std::string, Point<2>, std::less<>>>
  MeshDiscretization::getPoints2D(Context& ctx) const noexcept {
    return this->pimpl->getPoints2D(ctx);
  }  // end of getPoints2D

  OptionalReference<const std::map<std::string, Point<3>, std::less<>>>
  MeshDiscretization::getPoints3D(Context& ctx) const noexcept {
    return this->pimpl->getPoints3D(ctx);
  }  // end of getPoints3D

  OptionalReference<
      const std::map<std::string, std::vector<Point<2>>, std::less<>>>
  MeshDiscretization::getPointsSets2D(Context& ctx) const noexcept {
    return this->pimpl->getPointsSets2D(ctx);
  }  // end of getPointsSets2D

  OptionalReference<
      const std::map<std::string, std::vector<Point<3>>, std::less<>>>
  MeshDiscretization::getPointsSets3D(Context& ctx) const noexcept {
    return this->pimpl->getPointsSets3D(ctx);
  }  // end of getPointsSets3D

  bool MeshDiscretization::addPoint(Context& ctx,
                                    std::string_view n,
                                    const Point<2>& pt) noexcept {
    return this->pimpl->addPoint(ctx, n, pt);
  }  // end of addPoint

  bool MeshDiscretization::addPoint(Context& ctx,
                                    std::string_view n,
                                    const Point<3>& pt) noexcept {
    return this->pimpl->addPoint(ctx, n, pt);
  }  // end of addPoint

  std::optional<Point<2>> MeshDiscretization::getPoint2D(
      Context& ctx, std::string_view n) const noexcept {
    return this->pimpl->getPoint2D(ctx, n);
  }  // end of getPoint2D

  std::optional<Point<3>> MeshDiscretization::getPoint3D(
      Context& ctx, std::string_view n) const noexcept {
    return this->pimpl->getPoint3D(ctx, n);
  }  // end of getPoint3D

  bool MeshDiscretization::addPointsSet(
      Context& ctx,
      std::string_view n,
      const std::vector<Point<2>>& pts) noexcept {
    return this->pimpl->addPointsSet(ctx, n, pts);
  }  // end of addPointsSet

  bool MeshDiscretization::addPointsSet(
      Context& ctx,
      std::string_view n,
      const std::vector<Point<3>>& pts) noexcept {
    return this->pimpl->addPointsSet(ctx, n, pts);
  }  // end of addPointsSet

  OptionalReference<const std::vector<Point<2>>>
  MeshDiscretization::getPointsSet2D(Context& ctx,
                                     std::string_view n) const noexcept {
    return this->pimpl->getPointsSet2D(ctx, n);
  }  // end of getPointsSet2D

  OptionalReference<const std::vector<Point<3>>>
  MeshDiscretization::getPointsSet3D(Context& ctx,
                                     std::string_view n) const noexcept {
    return this->pimpl->getPointsSet3D(ctx, n);
  }  // end of getPointsSet3D

  bool MeshDiscretization::addRigidBody(Context& ctx,
                                        std::string_view n,
                                        const RigidBodyHandle& b) noexcept {
    return this->pimpl->addRigidBody(ctx, n, b);
  }  // end of addRigidBody

  bool MeshDiscretization::addRigidBody(Context& ctx,
                                        std::string_view n,
                                        const Parameters& params) noexcept {
    return this->pimpl->addRigidBody(ctx, n, params);
  }  // end of addRigidBody

  std::optional<RigidBodyHandle> MeshDiscretization::getRigidBody(
      Context& ctx, std::string_view n) const noexcept {
    return this->pimpl->getRigidBody(ctx, n);
  }  // end of getRigidBody

#endif /* MGIS_HAVE_TFEL */

  MeshDiscretization::~MeshDiscretization() = default;

  const mfem::Array<size_type>& getMaterialsAttributes(
      const MeshDiscretization& m) noexcept {
    if (m.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      const auto& mesh = m.getMesh<true>();
      return mesh.attributes;
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    const auto& mesh = m.getMesh<false>();
    return mesh.attributes;
  }  // end of getMaterialsAttributes

  const mfem::Array<size_type>& getBoundariesAttributes(
      const MeshDiscretization& m) noexcept {
    if (m.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      const auto& mesh = m.getMesh<true>();
      return mesh.bdr_attributes;
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    const auto& mesh = m.getMesh<false>();
    return mesh.bdr_attributes;
  }  // end of getBoundariesAttributes

  size_type getSpaceDimension(const MeshDiscretization& m) noexcept {
    if (m.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      return m.getMesh<true>().SpaceDimension();
#else  /* MFEM_USE_MPI */
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
    return m.getMesh<false>().SpaceDimension();
  }  // end of getSpaceDimension

  template <bool parallel>
  void print_submeshes(
      std::ostream& os,
      const std::map<MeshDiscretization::AttributesList,
                     std::shared_ptr<SubMesh<parallel>>>& submeshes,
      const bool on_materials) {
    if (submeshes.empty()) {
      return;
    }
    if (on_materials) {
      os << "\n\n## Submeshes defined on materials\n";
    } else {
      os << "\n\n## Submeshes defined on boundaries\n";
    }
    for (const auto& [ids, s] : submeshes) {
      if (ids.getAttributes().empty()) {
        // this can't appen
        continue;
      }
      os << "\n- submesh associated with ";
      if (on_materials) {
        os << "materials identifiers:";
      } else {
        os << "boundaries identifiers:";
      }
      for (const auto& id : ids.getAttributes()) {
        os << " " << id;
      }
    }
  }  // end of print_submeshes

  template <>
  bool getInformation<MeshDiscretization>(
      Context&, std::ostream& os, const MeshDiscretization& m) noexcept {
    const auto& mnames = m.getMaterialsNames();
    os << "# Mesh\n\n"
       << "- parallel: "
       << (m.describesAParallelComputation() ? "true" : "false") << "\n\n";
    os << "- space dimension: " << getSpaceDimension(m);
    if (!mnames.empty()) {
      os << "\n\n## Materials\n";
      for (const auto& [id, n] : mnames) {
        os << "\n- '" << n << "' associated with identifier (" << id << ")";
      }
    }
    const auto& bnames = m.getBoundariesNames();
    if (!bnames.empty()) {
      os << "\n\n## Boundaries\n";
      for (const auto& [id, n] : bnames) {
        os << "\n- '" << n << "' associated with identifier (" << id << ")";
      }
    }
    if (m.describesAParallelComputation()) {
      print_submeshes<true>(os, m.pimpl->getSubMeshesOnMaterials<true>(), true);
      print_submeshes<true>(os, m.pimpl->getSubMeshesOnBoundaries<true>(),
                            false);
    } else {
      print_submeshes<false>(os, m.pimpl->getSubMeshesOnMaterials<false>(),
                             true);
      print_submeshes<false>(os, m.pimpl->getSubMeshesOnBoundaries<false>(),
                             false);
    }
    return true;
  }  // end of getInformation

  bool operator==(const MeshDiscretization& lhs,
                  const MeshDiscretization& rhs) noexcept {
    return lhs.pimpl.get() == rhs.pimpl.get();
  }  // end of operator==

  bool operator!=(const MeshDiscretization& lhs,
                  const MeshDiscretization& rhs) noexcept {
    return !(lhs == rhs);
  }  // end of operator !=

  bool check(Context& ctx,
             const MeshDiscretization& m,
             const LocationIdentifier& l) noexcept {
    if (isInvalid(l)) {
      return ctx.registerErrorMessage("given location identifier is invalid");
    }
    if (isValid(l.material_identifier)) {
      const auto& mids = getMaterialsAttributes(m);
      if (mids.Find(l.material_identifier->id) == -1) {
        return ctx.registerErrorMessage(
            "material identifier '" +
            std::to_string(l.material_identifier->id) +
            "' is not an attribute of the mesh");
      }
      return true;
    }
    ctx.assertOrTerminate(
        isValid(l.boundary_identifier),
        "internal error: isInvalid shall not have returned true");
    const auto& bids = getBoundariesAttributes(m);
    if (bids.Find(l.boundary_identifier->id) == -1) {
      return ctx.registerErrorMessage(
          "boundary identifier '" + std::to_string(l.boundary_identifier->id) +
          "' is not a boundary attribute of the mesh");
    }
    return true;
  }  // end of check

  mfem::Array<size_type> getInverseMapping(const ElementsMapping& m) {
    auto r = mfem::Array<size_type>(
        m.to_indexes.Size() == 0 ? 0 : m.to_indexes.Max() + 1);
    r = -1;
    for (size_type i = 0; i != m.to_indexes.Size(); ++i) {
      r[m.to_indexes[i]] = m.from_indexes[i];
    }
    return r;
  }  // end of getInverseMapping

  std::string getLocationDescription(const LocationIdentifier& l) noexcept {
    if (isInvalid(l)) {
      return "invalid location identifier";
    }
    if (isValid(l.material_identifier)) {
      return "material (" + std::to_string(l.material_identifier->id) + ")";
    }
    return "boundary (" + std::to_string(l.boundary_identifier->id) + ")";
  }  // end of getLocationDescription

  std::string getLocationDescription(const MeshDiscretization& m,
                                     const LocationIdentifier& l) noexcept {
    return m.getLocationDescription(l);
  }  // end of getLocationDescription

  std::vector<size_type> getMaterialsIdentifiers(attributes::Throwing,
                                                 const MeshDiscretization& m,
                                                 const Parameter& p) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    return m.getMaterialsIdentifiers(ctx, p) | or_raise;
  }

  std::vector<size_type> getBoundariesIdentifiers(attributes::Throwing,
                                                  const MeshDiscretization& m,
                                                  const Parameter& p) {
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    return m.getBoundariesIdentifiers(ctx, p) | or_raise;
  }  // end of getBoundariesIdentifiers

#ifdef MFEM_USE_MPI

  MPI_Comm getMPICommunicator(const MeshDiscretization& m) noexcept {
    const auto parallel = m.describesAParallelComputation();
    if (parallel) {
      return m.getMesh<true>().GetComm();
    }
    return MPI_COMM_SELF;
  }  // end of getMPICommunicator

#endif /* MFEM_USE_MPI */

  bool isMainProcess(const MeshDiscretization& m) noexcept {
#ifdef MFEM_USE_MPI
    int rank = 0;
    MPI_Comm_rank(getMPICommunicator(m), &rank);
    return rank == 0;
#else  /* MFEM_USE_MPI */
    static_cast<void>(m);
    return true;
#endif /* MFEM_USE_MPI */
  }    // isMainProcess

  void synchronize(Context& ctx, const MeshDiscretization& m) noexcept {
    if (m.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
      synchronize(ctx, getMPICommunicator(m));
#else  /* MFEM_USE_MPI */
      static_cast<void>(ctx);
      reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
    }
  }  // end of synchronize

#ifdef MGIS_HAVE_TFEL

  template <>
  MFEM_MGIS_EXPORT std::optional<Point<2>> makePoint<2>(
      Context& ctx, const MeshDiscretization& m, const Parameter& p) noexcept {
    const auto opts = m.getPoints<2>(ctx);
    if (isInvalid(opts)) {
      return {};
    }
    return makePoint<2>(ctx, *opts, p);
  }  // end of makePoint<2>

  template <>
  MFEM_MGIS_EXPORT std::optional<Point<3>> makePoint<3>(
      Context& ctx, const MeshDiscretization& m, const Parameter& p) noexcept {
    const auto opts = m.getPoints<3>(ctx);
    if (isInvalid(opts)) {
      return {};
    }
    return makePoint<3>(ctx, *opts, p);
  }  // end of makePoint<3>

  template <>
  MFEM_MGIS_EXPORT std::optional<std::vector<Point<2>>> makePointsSet<2>(
      Context& ctx, const MeshDiscretization& m, const Parameter& p) noexcept {
    const auto opointsSets = m.getPointsSets<2>(ctx);
    if (isInvalid(opointsSets)) {
      return {};
    }
    const auto opts = m.getPoints<2>(ctx);
    if (isInvalid(opts)) {
      return {};
    }
    return makePointsSet<2>(ctx, *opointsSets, *opts, p);
  }  // end of makePointsSet<2>

  template <>
  MFEM_MGIS_EXPORT std::optional<std::vector<Point<3>>> makePointsSet<3>(
      Context& ctx, const MeshDiscretization& m, const Parameter& p) noexcept {
    const auto opointsSets = m.getPointsSets<3>(ctx);
    if (isInvalid(opointsSets)) {
      return {};
    }
    const auto opts = m.getPoints<3>(ctx);
    if (isInvalid(opts)) {
      return {};
    }
    return makePointsSet<3>(ctx, *opointsSets, *opts, p);
  }  // end of makePointsSet<3>

  template <>
  MFEM_MGIS_EXPORT std::optional<std::vector<Point<2>>> makePointsOnCurve<2>(
      Context& ctx, const MeshDiscretization& m, const Parameters& p) noexcept {
    const auto opts = m.getPoints<2>(ctx);
    if (isInvalid(opts)) {
      return {};
    }
    return makePointsOnCurve<2>(ctx, *opts, p);
  }  // end of makePointsOnCurve<2>

  template <>
  MFEM_MGIS_EXPORT std::optional<std::vector<Point<3>>> makePointsOnCurve<3>(
      Context& ctx, const MeshDiscretization& m, const Parameters& p) noexcept {
    const auto opts = m.getPoints<3>(ctx);
    if (isInvalid(opts)) {
      return {};
    }
    return makePointsOnCurve<3>(ctx, *opts, p);
  }  // end of makePointsOnCurve<3>

#endif /* MGIS_HAVE_TFEL */

}  // end of namespace mfem_mgis
