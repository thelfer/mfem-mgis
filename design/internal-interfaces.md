# Internal interfaces — design for cohesive zone models

- **Issue:** [#563](https://github.com/thelfer/mfem-mgis/issues/563) — *Add cohesive zone models support along inner boundaries*
- **Status:** design only, no implementation yet
- **Labels:** `enhancement`, `mechanics`, `heat-transfer`

This note records the design that was agreed for introducing *internal
interfaces* in `MeshDiscretization`, as the foundation for cohesive zone
models (CZM) and, more generally, for any constitutive law living on a
surface inside the domain (thermal contact, adhesive joints, …).

## 1. Motivation

A cohesive zone model describes an interface through a traction–separation
law: the cohesive force `t` acting across the interface is a function of the
displacement jump `[u] = u⁺ − u⁻` (and of history variables), with a
softening/damage branch. The interface lies *inside* the domain — a crack
path, a material interface, an adhesive layer — rather than on the domain's
outer boundary.

The single kinematic requirement that drives the whole design is:

> the jump `[u]` must be able to become non‑zero, i.e. the two sides of the
> interface must own **independent degrees of freedom**.

Everything below follows from this.

## 2. Why node duplication (Option A)

Alternatives were examined and rejected:

- **Interior faces of a conforming mesh (a DG-style face integral).** On a
  conforming `H1` mesh the two elements sharing an interface face also share
  its DOFs, so `[u] ≡ 0`: there is no jump to integrate. DG works only
  because it uses a *discontinuous* space. A bulk solid must stay continuous
  away from the interface, so this route cannot open a crack.
- **Zero-width “3D” (cohesive) elements.** MFEM cannot integrate degenerate
  volume elements (vanishing Jacobian), and a shared-node version still gives
  `[u] ≡ 0`. An element owning its own nodes *is* the duplicated interface.
- **Mortar between two boundaries.** A mortar method couples two *separate*
  domains; it does not remove the need to separate the two sides first. For
  coincident, matching boundaries it degenerates to the explicit pairing
  below, at higher cost (and MFEM's `moonolith` mortar machinery is disabled
  in our build and does not support curved elements). It remains the right
  long-term answer for *non-conforming* interfaces (see §6).

**Decision (Option A):** duplicate the nodes along the interface so that it
becomes a pair of coincident *true* boundaries (each side belonging to a
single element). The two sides then own independent DOFs and `[u]` is
well-defined.

## 3. Design

### 3.1 The `InternalInterfaces` parameter

A new parameter `InternalInterfaces` is added to `MeshDiscretization`,
registered in `getParametersList()` and validated by `ParametersValidator`,
alongside `Materials` and `Boundaries`. It describes the internal interfaces
of the mesh, each by a name and by the material pair it separates.

### 3.2 A dedicated container

The interfaces are kept in a dedicated object owned by
`MeshDiscretization::Implementation`, exposed through
`MeshDiscretization::getInternalInterfaces()`. Each `InternalInterface`
records:

- its name;
- the material pair that locates it;
- the two sides (the boundary attributes created by the duplication);
- the **node-copy map**, i.e. the correspondence between the nodes of one
  side and the nodes of the other. This map *is* the pairing needed to
  evaluate the jump `[u]`, and is stored here so that later interface
  behaviour integrators can use it without recomputing it.

### 3.3 Localisation: material pair

An interface is located by the pair of materials it separates: it is the set
of interior faces whose two adjacent elements carry different material
attributes (the requested pair). This is:

- **exact** — no geometric tolerance is involved;
- **format-agnostic** — it relies only on the volume (element) attributes that
  every mesh format already provides;
- natural for the expected use cases (delamination, adhesive joints,
  bi-material interfaces).

Its limitation — no crack path *within* a single material — is accepted for
the first version (§5).

### 3.4 Duplication: element-local, hidden from the user

The duplication is performed by a helper, `duplicateNodesAlongInternalInterfaces`,
that is **hidden from the user**: when `InternalInterfaces` is present, the
mesh is loaded and the helper is called, and only the result is exposed
through `MeshDiscretization`.

The helper works *element-locally*:

1. for every element on one side (say side −), collect the nodes of **its**
   interface faces;
2. create one copy per original node (shared across all of that element's
   interface faces) and rewire only those faces to the copies;
3. leave the opposite side (side +) on the original nodes.

This makes the three conformity guarantees hold *by construction*:

- the two sides **match** — side −'s interface faces are literal copies of
  side + 's (same connectivity, same node order), and the copy map is the
  pairing;
- the **cut is clean** — copies are used only by the side − faces, originals
  only by the rest, so nothing dangles;
- the **bulk stays valid** — it is untouched except exactly at the interface.

MFEM provides the required primitives (`Mesh::AddVertex`,
`Element::SetVertices`, `Mesh::FinalizeMesh` → `SetAttributes`). Assigning the
interface boundary attribute to the freshly-discovered boundary faces must be
pinned down empirically during implementation.

### 3.5 Hiding the interfaces from the boundary views

Once created, the interface faces are boundary faces of the mesh, but they
must not be offered as ordinary boundaries. The interface attributes are
therefore removed from the boundary *views*:

- the MGIS-level `boundaries_names` map, and `getBoundaryName()`,
  `getBoundariesNames()`, `getBoundariesIdentifiers()`, `contains()`;
- the MFEM-level view returned by `getBoundariesAttributes()` (which currently
  forwards `mesh.bdr_attributes`).

They remain boundary faces in the mesh (topologically unavoidable); “removed”
means *hidden from the boundary views*, not erased from the mesh. They are
reachable only through the dedicated container.

### 3.6 Ordering inside the constructor

The duplication runs **after** the mesh is built and refined, and after the
material information is available (it keys on the material pair):

```
create mesh → uniform-refine → duplicate along the interfaces → names/boundaries
```

Duplicating the *refined* mesh means the copied interface faces are already
the fine ones and both sides receive the same subdivision, so they still match
(see the AMR limitation, §5).

## 4. Relation to the existing machinery

- The duplicated interface faces are ordinary MFEM boundary faces, so the
  existing boundary machinery applies: `PartialQuadratureSpace` already supports
  locations on boundaries, and boundary form integrators follow the pattern of
  `UniformImposedPressureBoundaryCondition`.
- MFront/MGIS already speak the CZM convention (`COHESIVEZONEMODEL` behaviour
  type, `OpeningDisplacement` → `CohesiveForce`, consistent tangent `Dt`), so
  the constitutive side needs no new work.
- The planned `InterfaceBehaviourIntegrators` (analogue of the behaviour
  integrators, but living on an interface) will reference an `InternalInterface`
  by name and use its copy map to evaluate `[u]`.

## 5. Limitations (first version)

These limitations are deliberate and must be documented, not silently ignored.

1. **`Restart` is forbidden.** `InternalInterfaces` together with
   `MeshReadMode: Restart` reports a clear error. The `Restart` path loads an
   already-partitioned mesh from per-processor checkpoint files
   (`loadMeshParallel`); there is no sequential mesh on which to duplicate
   before partitioning, and duplicating on a partitioned mesh (interfaces
   straddling processor boundaries) is out of scope.

2. **AMR is out of scope.** Internal interfaces assume a mesh that is *final
   after construction*. Construction-time uniform refinement is fine (the
   duplication runs after it), but refinement *during* the solve is not:
   - later refinement mints new interface nodes that the frozen copy map does
     not know about;
   - AMR is asymmetric by design, so refining one side without the other
     destroys the matching discretisation — `[u]` becomes undefined at the
     mismatch and collapses to zero at still-shared nodes. The failure is
     **silent** (wrong physics, no error).

   Until a non-conforming (mortar) route exists, in-solve adaptation must be
   refused (or gated) when `InternalInterfaces` is present.

3. **Restricted interface geometry.** The first version targets *linear*
   elements and a clean interface that does **not** touch the outer boundary.
   The hardest edge cases — nodes on the boundary of the interface region
   (where the cut meets the outer boundary) and higher-order mid-side/edge
   nodes — are deferred to later extensions.

4. **Same space on both sides.** The pairing and quadrature correspondence
   assume side + and side − share element type and order (true when the whole
   mesh does); a guard is worth adding.

## 6. Future work

- `InterfaceBehaviourIntegrators`: integrate the CZM law on the interface
  (boundary `PartialQuadratureSpace`, jump `[u]` via the stored copy map,
  consistent tangent into the Jacobian, action–reaction scatter to both sides).
- Non-conforming / mortar interfaces: the path to AMR and to multi-mesh
  coupling (ties the two sides through a mortar projection, tolerating
  mismatched discretisations).
- Generalisation of the duplication: higher-order elements and interfaces
  meeting the outer boundary.

## 7. Implementation plan (follow-up PRs)

1. `InternalInterfaces` parameter + `ParametersValidator` entry, and the
   dedicated container (`InternalInterface` / `InternalInterfaces`) with
   `getInternalInterfaces()`.
2. `duplicateNodesAlongInternalInterfaces`: material-pair face location +
   element-local duplication + attribute assignment, with the conformity
   checks of §3.4 as tests (matching side counts, bijective copy map onto
   coincident coordinates, boundary-face count growing by exactly
   2×(#interface faces), an untouched bulk element).
3. Hiding the interface attributes from the boundary views (§3.5).
4. The `Restart` guard (§5.1).
5. Documentation (user guide + developer guide) and the limitations of §5.