// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
#include "Root.h"

#include "Plant.h"

#include <numeric>

namespace CPlantBox {

/**
 * Constructs a root from given data.
 * The organ tree must be created, @see Organ::setPlant, Organ::setParent, Organ::addChild
 * Organ geometry must be created, @see Organ::addNode, ensure that this->getNodeId(0) == parent->getNodeId(pni)
 *
 * @param id        the organ's unique id (@see Organ::getId)
 * @param param     the organs parameters set, ownership transfers to the organ
 * @param alive     indicates if the organ is alive (@see Organ::isAlive)
 * @param active    indicates if the organ is active (@see Organ::isActive)
 * @param age       the current age of the organ (@see Organ::getAge)
 * @param length    the current length of the organ (@see Organ::getLength)
 * @param iheading  the initial heading of this root
 * @param pbl       base length of the parent root, where this root emerges
 * @param pni       local node index, where this root emerges
 * @param moved     indicates if nodes were moved in the previous time step (default = false)
 * @param oldNON    the number of nodes of the previous time step (default = 0)
 */
Root::Root(int id, std::shared_ptr<const OrganSpecificParameter> param, bool alive, bool active, double age, double length, Vector3d partialIHeading_, int pni, bool moved, int oldNON)
    : Organ(id, param, alive, active, age, length, partialIHeading_, pni, moved, oldNON) {
    insertionAngle = this->param()->theta;
}

/**
 * Constructor: Should be only called during simulation by Root::createLateral().
 * For base roots the initial node and node creation time must be set from outside
 *
 * @param plant_      	points to RootSystem
 * @param subType 		subType of root that is created
 * @param heading		heading of parent root at emergence
 * @param delay 		to give apical zone of parent time to develop
 * @param parent		parent root
 * @param pbl			parent base length
 * @param pni			parent node index
 */
Root::Root(std::shared_ptr<Organism> plant_, int subType, double delay, std::shared_ptr<Organ> parent, int pni)
    : Organ(plant_, parent, Organism::ot_root, subType, delay, pni) // <- OrganRandomParameter::realize() is called here
{
    assert(parent != nullptr && "Root::Root parent must be set");
    int ot = parent->organType();

    double beta;
    if (ot == Organism::ot_stem) {                                           // shootborne root emerging from stem
        int n = parent->getNumberOfChildren(Organism::ot_root, subType) + 1; // this is the n-th child
        auto stem = std::static_pointer_cast<Stem>(parent);
        auto rp = stem->getOrganRandomParameter();
        int num_roots = 1;                                 // per crown root whorl
        bool foundRule = false;
        for (int i = 0; i < rp->successorST.size() && !foundRule; i++) { // go through each successor rule
            if (parent->getApplyHere(i)) {                                  // relies on created_linking_node
                for (int j = 0; j < rp->successorST.at(i).size(); j++) {
                    int ot = parent->organType();
                    if ((rp->successorOT.size() > i) && (rp->successorOT.at(i).size() > j)) {
                        ot = rp->successorOT.at(i).at(j);
                    }
                    if (ot == Organism::ot_root && rp->successorST.at(i).at(j) == subType) {
                        if (rp->successorNo.size() > i) {
                            num_roots = rp->successorNo.at(i);
                        }
                        foundRule = true;
                        break;
                    }
                }
            }
        } // a getter would be nice, move applyHere(i, linkingNode) logic into OrganRandomParameter?
        // std::cout << "n: " << n << ", num_roots: " << num_roots << std::endl;
        beta = double(n - 1) / num_roots * 2. * M_PI; // initial rotation for shoot-borne root
    } else {
        beta = 2 * M_PI * plant.lock()->rand(); // initial rotation
    }
    double theta = param()->theta;
    if (parent->organType() != Organism::ot_seed) { // scale if not a baseRoot
        double scale = getRootRandomParameter()->f_sa->getValue(parent->getNode(pni), parent);
        theta *= scale;
    }
    setPartialInitialHeading(theta, beta);

    // the cast to Root is only valid (and evaluated) for a root parent; a seed parent (basal root) is never shoot-borne
    shootborne = (ot == Organism::ot_stem) || (ot == Organism::ot_leaf) || (ot == Organism::ot_root && std::static_pointer_cast<Root>(parent)->shootborne);
    if (!(ot == Organism::ot_seed)) {
        double creationTime = parent->getNodeCT(pni) + delay; // default
        // shoot-borne if attached to a stem or leaf, or to shoot-borne root
        if (!shootborne) {
            addNode(parent->getNode(pni), parent->getNodeId(pni), creationTime);
        } else {
            addNode(Vector3d(0., 0., 0.), parent->getNodeId(pni), creationTime); // relative coordinate = (0,0,0)
        }
    }
}

/**
 * @brief Sets the partial initial heading of the root using the angles @p theta and @p beta.
 */
void Root::setPartialInitialHeading(double theta, double beta) {
    insertionAngle = theta;
    partialIHeading = Vector3d::rotAB(theta, beta);
}

/**
 * Deep copies the organ into the new plant @param rs.
 * All laterals are deep copied, plant and parent pointers are updated.
 *
 * @param plant     the plant the copied organ will be part of
 */
std::shared_ptr<Organ> Root::copy(std::shared_ptr<Organism> rs) {
    auto r = std::make_shared<Root>(*this); // shallow copy
    r->parent = std::weak_ptr<Organ>();
    r->plant = rs;
    r->param_ = std::make_shared<RootSpecificParameter>(*param()); // copy parameters
    for (size_t i = 0; i < children.size(); i++) {
        r->children[i] = children[i]->copy(rs); // copy laterals
        r->children[i]->setParent(r);
    }
    return r;
}

/**
 * @brief Returns the length from the first node up to node index @p i.
 *
 * Roots with absolute coordinates sum up the distances between consecutive nodes,
 * shoot-borne roots (relative coordinates) use the default Organ implementation.
 */
double Root::getLength(int i) const {
    double l = 0.;
    for (int j = 0; j < i; j++) {
        l += getNode(j + 1).minus(getNode(j)).length();
    }
    return l;
}

/**
 * @brief Returns the absolute coordinate of node @p i.
 */
Vector3d Root::getNode(int i) const {
    if (this->isShootborne()) {
        return parent.lock()->getNode(parentNI).plus(nodes.at(i));
    } else {
        return nodes.at(i);
    }
}

/**
 * @brief Returns the absolute coordinates of all nodes.
 */
std::vector<Vector3d> Root::getNodes() const {
    Vector3d o = Vector3d(); // (0,0,0)
    if (this->isShootborne()) {
        o = parent.lock()->getNode(parentNI);
    }
    std::vector<Vector3d> v;
    for (int i = 0; i < getNumberOfNodes(); i++) {
        v.push_back(o.plus(nodes.at(i)));
    }
    return v;
}

/**
 * @brief Returns the heading (direction) of the segment ending at node @p n. For n == 0, returns the initial heading, for negative tip direction.
 */
Vector3d Root::heading(int n) const {
    int numberOfNodes = getNumberOfNodes();
    if (n < 0) {
        n = numberOfNodes - 1;
    }
    if (numberOfNodes > 1 && n > 0) {
        n = std::min(numberOfNodes - 1, n);
        Vector3d h = getNode(n).minus(getNode(n - 1));
        h.normalize();
        return h;
    } else {
        return getInitialHeading();
    }
}

/**
 * Analytical length of the single root at a given age
 *
 * @param age          age of the root [day]
 * @return             root length [cm]
 */
double Root::calcLength(double age) {
    assert(age >= 0 && "Root::calcLength() negative root age");
    return getRootRandomParameter()->f_gf->getLength(age, param()->r, param()->getK(), shared_from_this());
}

/**
 * Analytical age of the single root at a given length
 *
 * @param length   length of the root [cm]
 * @return local age [day]
 */
double Root::calcAge(double length) const {
    assert(length >= 0 && "Root::calcAge() negative root length");
    return getRootRandomParameter()->f_gf->getAge(length, param()->r, param()->getK(), shared_from_this());
}

/**
 * Simulates the development of the organ in a time span of @param dt days.
 *
 * @param dt        time step [day]
 * @param verbose   turns console output on or off
 */
void Root::simulate(double dt, bool verbose) {

    firstCall = true;
    moved = false;
    oldNumberOfNodes = nodes.size();

    const RootSpecificParameter &p = *param(); // rename

    if (alive) { // dead roots won't grow

        // increase age
        if (age + dt > p.rlt) { // root life time
            dt = p.rlt - age;   // remaining life span
            alive = false;      // this root is dead
        }
        age += dt;

        // probabilistic branching model
        if ((age > 0) && (age - dt <= 0)) { // the root emerges in this time step
            double P = getRootRandomParameter()->f_sbp->getValue(getNode(nodes.size() - 1), shared_from_this());
            if (P < 1.) {                       // P==1 means the lateral emerges with probability 1 (default case)
                double p = 1. - (1. - P * dt);  // probability of emergence in this time step
                if (plant.lock()->rand() > p) { // not rand()<p
                    age -= dt;                  // the root does not emerge in this time step
                }
            }
        }

        if (age > 0) { // unborn  roots have no children

            // children first (lateral roots grow even if base root is inactive)
            for (auto l : children) {
                l->simulate(dt, verbose);
            }

            if (active) {
                // length increment
                double age_ = calcAge(length); // root age as if grown unimpeded (lower than real age)
                double dt_;                    // time step
                if (age < dt) {                // the root emerged in this time step, adjust time step
                    dt_ = age;
                } else {
                    dt_ = dt;
                }
                double targetlength = calcLength(age_ + dt_) + this->epsilonDx;

                double e = targetlength - length; // unimpeded elongation in time step dt
                double scale = getRootRandomParameter()->f_se->getValue(getNode(nodes.size() - 1), shared_from_this());
                double dl = std::max(scale * e, 0.); //  length increment = calculated length + increment from last time step too small to be added
                length = getLength();
                this->epsilonDx = 0.; // now it is "spent" on targetlength (no need for -this->epsilonDx in the following)
                // create geometry
                if (p.laterals) { // root has children
                    /* basal zone */
                    if ((dl > 0) && (length < p.lb)) { // length is the current length of the root
                        if (length + dl <= p.lb) {
                            createSegments(dl, dt_, verbose);
                            length += dl; // - this->epsilonDx;
                            dl = 0;
                        } else {
                            double ddx = p.lb - length;
                            createSegments(ddx, dt_, verbose);
                            dl -= ddx; // ddx already has been created
                            length = p.lb;
                            //							if(this->epsilonDx != 0){//this sould not happen as p.lb was redefined in
                            // rootparameter::realize to avoid this 								throw std::runtime_error("Root::simulate: p.lb - length < dxMin");
                            // } // this could happen, if the tip ends in this section
                        }
                    }
                    /* branching zone */
                    if ((dl > 0) && (length >= p.lb)) {
                        double s = p.lb; // summed length
                        for (size_t i = 0; ((i < p.ln.size()) && (dl > 0)); i++) {
                            s += p.ln.at(i);
                            if (length <= s) { // need "<=" instead of "<" => in some cases ln.at(i) == 0 when adapting ln to dxMin (@see rootrandomparameter::realize())

                                if (i == created_linking_node) { // new lateral
                                    createLateral(dt_, verbose);
                                }

                                if (length < s) // because with former check we have (length<=s)
                                {
                                    if (length + dl <= s) { // finish within inter-lateral distance i
                                        createSegments(dl, dt_, verbose);
                                        length += dl; //- this->epsilonDx;
                                        dl = 0;
                                    } else { // grow over inter-lateral distance i
                                        double ddx = s - length;
                                        createSegments(ddx, dt_, verbose);
                                        dl -= ddx;
                                        length = s;
                                        //									if(this->epsilonDx != 0){//this sould not happen
                                        // as p.lb was redefined in rootparameter::realize to avoid this 										throw
                                        // std::runtime_error( "Root::simulate: p.ln.at(i) - length < dxMin"); 									} // this could happen,
                                        // if the tip ends in this section
                                    }
                                }
                            }
                        }

                        if ((p.ln.size() == created_linking_node) && (getLength(true) - s > -1e-9)) {
                            createLateral(dt_, verbose);
                        }
                    }
                    /* apical zone */
                    if (dl > 0) {
                        createSegments(dl, dt_, verbose);
                        length += dl; // - this->epsilonDx;
                    }
                } else { // no laterals

                    if (dl > 0) {
                        createSegments(dl, dt_, verbose);
                        length += dl; //- this->epsilonDx;
                    }
                } // if lateralgetLengths
            } // if active
            active = getLength(false) <= (p.getK() * (1 - 1e-11)); // become inactive, if final length is nearly reached
        }
    } // if alive
}

/**
 * @brief Returns the growth increment vector for the next segment.
 *
 * Queries the tropism function (f_tf) to obtain heading angles alpha/beta,
 * then rotates the heading frame accordingly.
 *
 * @param p    Coordinates of the previous node.
 * @param sdx  Length of the next segment [cm].
 * @param n    Node index used to determine the current heading (-1 = last node).
 * @return     Increment vector of length @p sdx in the growth direction.
 */
Vector3d Root::getIncrement(const Vector3d &p, double sdx, int n) {
    Vector3d h = heading(n);
    Matrix3d ons = Matrix3d::ons(h);
    Vector2d ab = getOrganRandomParameter()->f_tf->getHeading(p, ons, dx(), shared_from_this());
    Vector3d sv = ons.times(Vector3d::rotAB(ab.x, ab.y));
    return sv.times(sdx);
}

/**
 * @brief Creates polyline segments totalling length @p l.
 *
 * On the first call shifts the last existing node
 * if it is shorter than dx(), then appends new nodes at intervals of dx().
 * Residual growth smaller than dxMin() is stored in epsilonDx.
 *
 * @param l         Total length of new segments to create [cm].
 * @param dt        Current time step [days] (used for creation-time calculation).
 * @param verbose   If true, print diagnostic output.
 */
void Root::createSegments(double l, double dt, bool verbose) {
    if (l == 0) {
        std::cout << "Root::createSegments: zero length encountered \n";
        return;
    }
    if (l < 0) {
        std::cout << "Root::createSegments: negative length encountered \n";
        return;
    }
    // shift first node to axial resolution
    double shiftl = 0; // length produced by shift
    int nn = nodes.size();
    if (firstCall) { // first call of createSegments (in simulate)
        firstCall = false;
        // don t move first node
        bool notFirstNode = (nn > 1);
        bool notChildBaseNode = (children.empty() || (nn - 1 != std::static_pointer_cast<Organ>(children.back())->getParentNI()));
        // don't move a child base node
        if (notFirstNode && notChildBaseNode) {
            Vector3d n2 = nodes.at(nn - 2);
            Vector3d n1 = nodes.at(nn - 1);
            Vector3d h = n1.minus(n2);
            double olddx = h.length();        // length of last segment
            if (olddx < dx() * (1 - 1e-10)) { // shift node instead of creating a new node
                shiftl = std::min(dx() - olddx, l);
                double sdx = olddx + shiftl; // length of new segment
                h.normalize();
                nodes.at(nn - 1) = Vector3d(n2.plus(h.times(sdx)));
                double et = this->calcCreationTime(getLength(true) + shiftl, dt);
                nodeCTs.at(nn - 1) = et; // in case of impeded growth the node emergence time is not exact anymore, but might break down to temporal resolution
                moved = true;
                l -= shiftl;
                if (l <= 0) { // == 0 should be enough
                    return;
                }
            } else {
                moved = false;
            }
        } else {
            moved = false;
        }
    } // first call

    // create n+1 new nodes
    double sl = 0; // summed length of created segment
    int n = floor(l / dx());
    for (int i = 0; i < n + 1; i++) {
        double sdx;  // segment length (<=dx)
        if (i < n) { // normal case
            sdx = dx();
        } else { // last segment
            sdx = l - n * dx();
            if (sdx < dxMin() * (1 - 1e-10)) { // quit if l is too small
                this->epsilonDx = sdx;
                return;
            }
            this->epsilonDx = 0; // no residual
        }
        sl += sdx;
        Vector3d newnode;
        Vector3d newdx = getIncrement(getNode(getNumberOfNodes() - 1), sdx);
        newnode = Vector3d(nodes.back().plus(newdx));
        double et = this->calcCreationTime(getLength(true) + shiftl + sl, dt);
        // here length or get length? it s the same because epsilonDx was set back to 0 at beginning of simulate no?
        // in case of impeded growth the node emergence time is not exact anymore,
        // but might break down to temporal resolution
        addNode(newnode, et);
    }
}

/**
 * @return The RootTypeParameter from the plant
 */
std::shared_ptr<RootRandomParameter> Root::getRootRandomParameter() const { return std::static_pointer_cast<RootRandomParameter>(plant.lock()->getOrganRandomParameter(Organism::ot_root, param_->subType)); }

/**
 * @return Parameters of the specific root
 */
std::shared_ptr<const RootSpecificParameter> Root::param() const { return std::static_pointer_cast<const RootSpecificParameter>(param_); }

/**
 * @copydoc Organ::getParameter
 *
 * Note:
 * lnMean, and lnDev denotes the mean and standard deviation of the inter-lateral distance of this organ
 * ln_mean, and ln_dev is the mean and standard deviation from the RootRandomParmaeters
 */
double Root::getParameter(std::string name, std::map<std::string, double> addParams) const {
    // specific parameters
    if (name == "type") {
        return this->param_->subType;
    } // delete to avoid confusion?
    if (name == "subType") {
        return this->param_->subType;
    } // organ sub-type [-]
    if (name == "lb") {
        return param()->lb;
    } // basal zone [cm]
    if (name == "la") {
        return param()->la;
    } // apical zone [cm]
    if (name == "r") {
        return param()->r;
    } // initial growth rate [cm day-1]
    if (name == "theta") {
        return insertionAngle;
    } // angle between root and parent root [rad]
    if (name == "theta_deg") {
        return insertionAngle / M_PI * 180.;
    } // angle between root and parent root [°]
    if (name == "rlt") {
        return param()->rlt;
    } // root life time [day]
    // specific parameters member functions
    if (name == "nob") {
        return param()->nob();
    } // number of lateral emergence nodes/branching points
    if (name == "k") {
        return param()->getK();
    }; // maximal root length [cm]
    if (name == "lmax") {
        return param()->getK();
    }; // maximal root length [cm]
    // further
    if (name == "lnMean") { // mean lateral distance [cm]
        auto &v = param()->ln;
        if (v.size() > 0) {
            return std::accumulate(v.begin(), v.end(), 0.0) / v.size();
        } else {
            return 0;
        }
    }
    if (name == "lnDev") { // standard deviation of lateral distance [cm]
        auto &v = param()->ln;
        double mean = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
        double sq_sum = std::inner_product(v.begin(), v.end(), v.begin(), 0.0);
        return std::sqrt(sq_sum / v.size() - mean * mean);
    }
    if (name == "rootLength") {
        return getLength(true);
    } // root length [cm], same as length, but a SegmentAnalyser::getParameter call would give the segment length
    if (name == "volume") {
        return param()->a * param()->a * M_PI * getLength(true);
    } // root volume [cm^3]
    if (name == "surface") {
        return 2 * param()->a * M_PI * getLength(true);
    } // root surface [cm^2]
    return Organ::getParameter(name, addParams); // pass to base class
}

/**
 * @return Quick info about the object for debugging
 * additionally, use param()->toString() and getOrganRandomParameter()->toString() to obtain all information.
 */
std::string Root::toString() const {
    std::stringstream newstring;
    newstring << "; initial heading: " << getInitialHeading().toString() << ", parent node index" << parentNI << ".";
    return Organ::toString() + newstring.str();
}

/**
 * Static root
 */

StaticRoot::StaticRoot(int id, std::shared_ptr<const OrganSpecificParameter> param, double length, int pni) : Root(id, param, true, false, 0., length, Vector3d(0., 0., -1.), pni, false, 0) {}

void StaticRoot::initializeLaterals() {
    assert(lateralNodeIndices.size() == lateralTypes.size() && lateralNodeIndices.size() == lateralDelays.size() && "Root::Root parent must be set");
    // std::cout << lateralNodeIndices.size() << "\n";
    for (int i = 0; i < lateralNodeIndices.size(); i++) {
        int lni = lateralNodeIndices.at(i); // rename
        std::shared_ptr<Organ> lateral = plant.lock()->createRoot(lateralTypes.at(i), lateralDelays.at(i), shared_from_this(), lni);
        // lateral->addNode(getNode(lni), getNodeId(lni), lateralDelays.at(i));
        if (lateral) {
            this->addChild(lateral);
        }
    }
}

OrganState Root::getState() const {
    OrganState s = Organ::getState();
    stateSet(s, "insertionAngle", insertionAngle);
    stateSet(s, "shootborne", shootborne);
    if (auto p = param()) {
        stateSet(s, "param.lb", p->lb);
        stateSet(s, "param.la", p->la);
        stateSet(s, "param.ln", p->ln);
        stateSet(s, "param.r", p->r);
        stateSet(s, "param.theta", p->theta);
        stateSet(s, "param.rlt", p->rlt);
        stateSet(s, "param.laterals", p->laterals);
    }
    return s;
}

void Root::setState(const OrganState &state, const std::map<int, std::shared_ptr<Organ>> &organs) {
    Organ::setState(state, organs);
    if (param_) {
        auto p = std::make_shared<RootSpecificParameter>(*param());
        stateGet(state, "subType", p->subType);
        stateGet(state, "param.a", p->a);
        stateGet(state, "param.lb", p->lb);
        stateGet(state, "param.la", p->la);
        stateGet(state, "param.ln", p->ln);
        stateGet(state, "param.r", p->r);
        stateGet(state, "param.theta", p->theta);
        stateGet(state, "param.rlt", p->rlt);
        stateGet(state, "param.laterals", p->laterals);
        param_ = p;
    }
    stateGet(state, "insertionAngle", insertionAngle);
    stateGet(state, "shootborne", shootborne);
}

OrganState StaticRoot::getState() const {
    OrganState s = Root::getState();
    stateSet(s, "lateralNodeIndices", lateralNodeIndices);
    stateSet(s, "lateralTypes", lateralTypes);
    stateSet(s, "lateralDelays", lateralDelays);
    return s;
}

void StaticRoot::setState(const OrganState &state, const std::map<int, std::shared_ptr<Organ>> &organs) {
    Root::setState(state, organs);
    stateGet(state, "lateralNodeIndices", lateralNodeIndices);
    stateGet(state, "lateralTypes", lateralTypes);
    stateGet(state, "lateralDelays", lateralDelays);
}

} // end namespace CPlantBox
