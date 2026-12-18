// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
#include "leafparameter.h"

#include "Organism.h"
#include "tropism.h"

#include <algorithm>
#include <assert.h>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace CPlantBox {

/**
 * @return Mean maximal leaf length of this leaf type
 */
double LeafSpecificParameter::getK() const {
    double l = std::accumulate(ln.begin(), ln.end(), 0.); // branchning zone
    return l + la + lb;
}

/**
 * @copydoc OrganParameter::toString()
 */
std::string LeafSpecificParameter::toString() const {
    std::stringstream str;
    str << "Leaf" << std::endl;
    str << "subType\t" << subType << std::endl;
    str << "lb\t" << lb << std::endl << "la\t" << la << std::endl;
    str << "r\t" << r << std::endl << "a\t" << a << std::endl;
    str << "theta\t" << theta << std::endl << "rlt\t" << rlt << std::endl;
    str << "areaMax\t" << areaMax << std::endl << "laterals\t" << laterals << std::endl;
    str << "ln\t";
    for (int i = 0; i < ln.size(); i++) {
        str << ln[i] << " ";
    }
    str << std::endl;
    return str.str();
}

/**
 * Default constructor sets up hashmaps for class introspection
 */
LeafRandomParameter::LeafRandomParameter(std::shared_ptr<Organism> plant) : OrganRandomParameter(plant) {
    // base class default values
    name = "undefined";
    organType = Organism::ot_leaf;
    subType = -1;
    f_tf = std::make_shared<Tropism>(plant);
    bindParameters();
}

/**
 * @copydoc OrganRandomParameter::copy()
 */
std::shared_ptr<OrganRandomParameter> LeafRandomParameter::copy(std::shared_ptr<Organism> plant) {
    // std::cout << "LeafRandomParameter::copy\n"<< std::flush;
    auto r = std::make_shared<LeafRandomParameter>(*this); // copy constructor breaks class introspection
    r->plant = plant;
    r->bindParameters();         // fix class introspection
    r->f_tf = f_tf->copy(plant); // copy call back classes
    r->f_gf = f_gf->copy();
    r->f_se = f_se->copy();
    r->f_sa = f_sa->copy();
    r->f_sbp = f_sbp->copy();
    return r;
}

/**
 * @copydoc OrganRandomParameter::realize()
 *
 * Creates a specific leaf from the leaf type parameters.
 * @return Specific leaf parameters derived from the leaf type parameters
 */
std::shared_ptr<OrganSpecificParameter> LeafRandomParameter::realize() {
    auto p = std::make_shared<LeafSpecificParameter>();
    auto pl = plant.lock();
    p->subType = subType;
    p->a = std::max(a + pl->randn() * as, 0.);
    p->ldelay = std::max(ldelay + pl->randn() * ldelays, 0.);
    std::vector<double> ln_; // stores the inter-distances
    double res;
    double nob_sd = pl->randn() * nobs();
    int nob_real = round(std::max(nob() + nob_sd, 0.)); // real maximal number of branching points
    bool hasLaterals = (successorST.size() > 0) && (nob_real > 0); // without branching points there are no laterals
    if ((shapeType == shape_2D) && (leafGeometry.size() == 0)) // because default value of shapeType is shape_2D
    {
        std::cout << "shapeType set to shape_2D but no 2D shape data given, set shapeType to cylinder" << std::endl;
        shapeType = shape_cylinder;
    }
    if (dx <= dxMin) {
        std::cout << "dx <= dxMin, dxMin set to dx/2" << std::endl;
        this->dxMin = dx / 2;
    }
    if (!hasLaterals) { // no laterals
        // length of sheath or petiole => basal zone has a meaning even without lateral
        p->lb = std::max(lb + pl->randn() * lbs, double(0));
        double lmax_ = std::max(lmax + pl->randn() * lmaxs, 0.); // adapt total length
        res = lmax_ - floor(lmax_ / dx) * dx;
        if (res < dxMin && res != 0) {
            if (res <= dxMin / 2) {
                lmax_ -= res;
            } else {
                lmax_ = floor(lmax_ / dx) * dx + dxMin;
            }
        } // make la_ compatible with dx() and dxMin()
        p->la = lmax_ - p->lb;
    } else {
        p->lb = std::max(lb + pl->randn() * lbs, double(0)); // length of basal zone
        p->la = std::max(la + pl->randn() * las, double(0)); // length of apical zone
        res = p->lb - floor(p->lb / dx) * dx;
        if (res < dxMin) {
            if (res <= dxMin / 2) {
                p->lb -= res;
            } else {
                p->lb = floor(p->lb / dx) * dx + dxMin;
            }
        }

        res = p->la - floor(p->la / dx) * dx;
        if (res < dxMin && res != 0) {
            if (res <= dxMin / 2) {
                p->la -= res;
            } else {
                p->la = floor(p->la / dx) * dx + dxMin;
            }
        }
        double ln_mean = ln;
        if (ln < dxMin * 0.99 && ln != 0) {
            std::cout << "\nLeafRandomParameter::realize inter-lateral distance (ln) " << ln << " below minimum resolution (dxMin) " << dxMin << ". ln set to dxMin" << std::endl;
            ln_mean = dxMin;
        }

        int nob1 = std::max((lmax - p->la - p->lb) / ln_mean + 1, 1.);                           // use new la_, lb_ and ln_mean
        int nob_ = std::min(std::max(round(nob1 + pl->randn() * nobs()), 1.), double(nob_real)); // maximal number of branches +1
        int latMissing = nob_real - nob_;
        int latExtra1 = floor(latMissing / nob_); // mean number of extra laterals per branching point to keep correct number
        int latExtra2 = latMissing - latExtra1 * (nob_);
        int latExtra2_ = latExtra2;
        // at end of basal zone
        for (int j = 0; j < latExtra1; j++) {
            ln_.push_back(0);
        }
        if (latExtra2_ > 0) {
            ln_.push_back(0);
            latExtra2_--;
        }
        switch (lnf) {
        case 0:                                                     // homogeneously distributed leaf nodes
            for (int i = 0; i < nob_ - 1; i++) {                    // create inter-leaf distances
                double d = std::max(ln + pl->randn() * lns, dxMin); // Normal function of equal internode distance
                res = d - floor(d / dx) * dx;
                if (res < dxMin && res != 0) {
                    if (res <= dxMin / 2) {
                        d -= res;
                    } else {
                        d = floor(d / dx) * dx + dxMin;
                    }

                } // make ln compatible with dx() and dxMin().

                ln_.push_back(d);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_--;
                }
            }
            break;
        case 1:                                                                    // nodes distance increase linearly TODO
            for (int i = 0; i < nob_ * 2 - 1; i++) {                               // create inter-leaf distances
                double d = std::max(ln_mean * (1 + i) + pl->randn() * lns, dxMin); // std::max(  );//ln + randn()*lns,1e-9);
                res = d - floor(d / dx) * dx;
                if (res < dxMin && res != 0) {
                    if (res <= dxMin / 2) {
                        d -= res;
                    } else {
                        d = floor(d / dx) * dx + dxMin;
                    }

                } // make ln compatible with dx() and dxMin().
                ln_.push_back(d);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_ -= 0.5;
                }
                ln_.push_back(0);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_ -= 0.5;
                }
            }
            break;
        case 2:                                                                    // nodes distance decrease linearly TODO
            for (int i = 0; i < nob_ - 1; i++) {                                   // create inter-leaf distances
                double d = std::max(ln_mean * (1 + i) + pl->randn() * lns, dxMin); // std::max(  );//ln + randn()*lns,1e-9);
                res = d - floor(d / dx) * dx;
                if (res < dxMin && res != 0) {
                    if (res <= dxMin / 2) {
                        d -= res;
                    } else {
                        d = floor(d / dx) * dx + dxMin;
                    }

                } // make ln compatible with dx() and dxMin().

                ln_.push_back(d);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_--;
                }
            }
            break;
        case 3:                                                          // nodes distance increase exponential TODO
            for (int i = 0; i < nob_ - 1; i++) {                         // create inter-leaf distances
                double d = std::max(ln_mean + pl->randn() * lns, dxMin); // std::max(  );//ln + randn()*lns,1e-9);
                res = d - floor(d / dx) * dx;
                if (res < dxMin && res != 0) {
                    if (res <= dxMin / 2) {
                        d -= res;
                    } else {
                        d = floor(d / dx) * dx + dxMin;
                    }

                } // make ln compatible with dx() and dxMin().

                ln_.push_back(d);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_--;
                }
            }
            break;
        case 4:                                                                    // nodes distance decrease exponential TODO
            for (int i = 0; i < nob_ * 2 - 1; i++) {                               // create inter-leaf distances
                double d = std::max(ln_mean / (1 + i) + pl->randn() * lns, dxMin); // std::max(  );//ln + randn()*lns,1e-9);
                res = d - floor(d / dx) * dx;
                if (res < dxMin && res != 0) {
                    if (res <= dxMin / 2) {
                        d -= res;
                    } else {
                        d = floor(d / dx) * dx + dxMin;
                    }

                } // make ln compatible with dx() and dxMin().

                ln_.push_back(d);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_ -= 0.5;
                }
                ln_.push_back(0);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_ -= 0.5;
                }
            }
            break;
        case 5:                                                                    // nodes distance decrease exponential
            for (int i = 0; i < nob_ * 2 - 1; i++) {                               // create inter-leaf distances
                double d = std::max(ln_mean / (1 + i) + pl->randn() * lns, dxMin); // std::max(  );//ln + randn()*lns,1e-9);
                res = d - floor(d / dx) * dx;
                if (res < dxMin && res != 0) {
                    if (res <= dxMin / 2) {
                        d -= res;
                    } else {
                        d = floor(d / dx) * dx + dxMin;
                    }

                } // make ln compatible with dx() and dxMin().

                ln_.push_back(d);
                for (int j = 0; j < latExtra1; j++) {
                    ln_.push_back(0);
                }
                if (latExtra2_ > 0) {
                    ln_.push_back(0);
                    latExtra2_--;
                }
            }
            break;
        default:
            throw std::invalid_argument("LeafRandomParameter::realize: unsupported leaf node distribution (lnf=" + std::to_string(lnf) + ")");
        }
    }
    p->laterals = hasLaterals;
    p->ln = ln_;
    p->r = std::max(r + pl->randn() * rs, 0.);
    p->width_blade = std::max(Width_blade + pl->randn() * Width_blades, 0.);
    p->width_petiole = std::max(Width_petiole + pl->randn() * Width_petioles, 0.);
    p->theta = std::max(theta + pl->randn() * thetas, 0.);
    p->rlt = std::max(rlt + pl->randn() * rlts, 0.);
    p->areaMax = std::max(areaMax + pl->randn() * areaMaxs, 0.);
    return p;
}

/**
 * todo docme
 *
 * todo I have no idea why this holds...
 */
double LeafRandomParameter::nobs() const {
    double nobs = 0;
    if (ln > 0) {
        nobs = (lmaxs / lmax - lns / ln) * lmax / ln; // error propagation
        if (la > 0) {
            nobs -= (las / la - lns / ln) * la / ln;
        }
        if (lb > 0) {
            nobs -= (lbs / lb - lns / ln) * lb / ln;
        }
    }
    return std::max(nobs, 0.);
}

/**
 * @copydoc OrganRandomParameter::toString()
 *
 * We need to add the parameters that are not in the hashmaps (i.e. successor, and successorP)
 */
std::string LeafRandomParameter::toString(bool verbose) const {

    if (verbose) {
        std::string s = OrganRandomParameter::toString(true);
        std::stringstream str;

        str << "leafGeometryPhi\t";
        for (int i = 0; i < leafGeometryPhi.size(); i++) {
            str << leafGeometryPhi[i] << " ";
        }
        str << "\t" << description.at("leafGeometryPhi") << std::endl;
        str << "leafGeometryX\t";
        for (int i = 0; i < leafGeometryX.size(); i++) {
            str << leafGeometryX[i] << " ";
        }
        str << "\t" << description.at("leafGeometryX") << std::endl;

        return s.insert(s.length(), str.str());
    } else {
        return OrganRandomParameter::toString(false);
    }
}

/**
 *
 */
void LeafRandomParameter::createGeometry() {
    if (parametrisationType == 0) {
        createLeafRadialGeometry(leafGeometryPhi, leafGeometryX, geometryN);
    } else if (parametrisationType == 1) {
        createLeafGeometry(leafGeometryPhi, leafGeometryX, geometryN);
    } else {
        std::cout << "LeafRandomParameter::createGeometry(): Warning! unknown parametrisation type, could not create leaf geometry \n";
    }
}

/**
 * @copydoc OrganRandomParameter::readXML()
 *
 * We need to add the parameters that are not in the hashmaps (i.e. successor, and successorP)
 *
 * If the parameter successor or successorP are not in the element, they are set to zero size.
 */
void LeafRandomParameter::readXML(tinyxml2::XMLElement *element, bool verbose) {
    OrganRandomParameter::readXML(element, verbose);
    tinyxml2::XMLElement *p = element->FirstChildElement("parameter");
    leafGeometryPhi.resize(0);
    leafGeometryX.resize(0);
    while (p) {
        std::string key = p->Attribute("name");
        if (key.compare("leafGeometry") == 0) {
            if ((p->Attribute("phi")) && (p->Attribute("x"))) {
                std::vector<double> leafGeometryPhi_ = string2vector(p->Attribute("phi"), 0.0);
                leafGeometryPhi.insert(leafGeometryPhi.end(), leafGeometryPhi_.begin(), leafGeometryPhi_.end()); // in case leaf geometry data is on several lines

                std::vector<double> leafGeometryX_ = string2vector(p->Attribute("x"), 0.0);
                leafGeometryX.insert(leafGeometryX.end(), leafGeometryX_.begin(), leafGeometryX_.end());
            } else {
                throw std::invalid_argument("LeafRandomParameter::readXML: 'x' or 'phi' tag not found in leafGeometry parameter description");
            }
        }
        p = p->NextSiblingElement("parameter");
    }
    if (shapeType == 2) {
        createGeometry();
    }
}

/**
 * @copydoc OrganRandomParameter::writeXML()
 *
 * We need to add the parameters that are not in the hashmaps (i.e. successor, and successorP)
 */
tinyxml2::XMLElement *LeafRandomParameter::writeXML(tinyxml2::XMLDocument &doc, bool comments) const {
    tinyxml2::XMLElement *element = OrganRandomParameter::writeXML(doc, comments);
    for (int i = 0; i < leafGeometryPhi.size(); i++) {
        tinyxml2::XMLElement *p = doc.NewElement("parameter");
        p->SetAttribute("name", "leafGeometry");
        p->SetAttribute("phi", leafGeometryPhi[i]);
        p->SetAttribute("x", leafGeometryX[i]);
        element->InsertEndChild(p);
        if (comments) {
            std::string str = description.at("leafGeometryPhi");
            tinyxml2::XMLComment *c = doc.NewComment(str.c_str());
            element->InsertEndChild(c);
        }
    }
    return element;
}

/**
 * Sets up class introspection by linking parameter names to their class members,
 * additionally adds a description for each parameter, for toString and writeXML
 */
void LeafRandomParameter::bindParameters() {
    OrganRandomParameter::bindParameters();
    bindParameter("shapeType", &shapeType, "Leaf shape type for definition of area and volume (cylinder = 0, cuboid = 1, user-defined 2D shape= 2)");
    bindParameter("Width_petiole", &Width_petiole, "Width of petiole [cm]", &Width_petioles); // when leaf defined as a cuboid
    bindParameter("Width_blade", &Width_blade, "Width of blade [cm]", &Width_blades);         // when leaf defined as a cuboid
    bindParameter("lb", &lb, "Petiole length [cm]", &lbs);
    bindParameter("la", &la, "Leaf blade length [cm]", &las);
    bindParameter("ln", &ln, "Distance between sub leaves[cm]", &lns);
    bindParameter("lmax", &lmax, "Maximal leaf length [cm]", &lmaxs);
    bindParameter("areaMax", &areaMax, "Maximal leaf area [cm2]", &areaMaxs);
    bindParameter("r", &r, "Initial growth rate [cm day-1]", &rs);
    bindParameter("RotBeta", &rotBeta, "RevRotation of the leaf");
    bindParameter("BetaDev", &betaDev, "RevRotation deviation");
    bindParameter("InitBeta", &initBeta, "Initial RevRotation");
    bindParameter("tropismT", &tropismT, "Type of leaf tropism (plagio = 0, gravi = 1, exo = 2, hydro, chemo = 3)");
    bindParameter("tropismN", &tropismN, "Number of trials of leaf tropism");
    bindParameter("tropismS", &tropismS, "Mean value of expected change of leaf tropism [1/cm]");
    bindParameter("tropismAge", &tropismAge, "Age at which organ switch tropism", &tropismAges);
    bindParameter("theta", &theta, "Angle between leaf and parent leaf [rad]", &thetas);
    bindParameter("rlt", &rlt, "Leaf life time [day]", &rlts);
    bindParameter("gf", &gf, "Growth function number [1]");
    bindParameter("lnf", &lnf, "Type of inter-branching distance (0 homogeneous, 1 linear inc, 2 linear dec, 3 exp inc, 4 exp dec)");
    bindParameter("parametrisationType", &parametrisationType, "Leaf geometry parametrisation type");
    bindParameter("geometryN", &geometryN, "Leaf geometry resolution");
    bindParameter("isPseudostem", &isPseudostem, "Do the leaf sheaths make a pseudostem?");
    description["leafGeometryPhi"] = "Leaf geometry parametrisation parameter";
    description["leafGeometryX"] = "Leaf geometry parametrisation";
}

/**
 * resamples incoming leaf geometry (radial star domain) to N y-coordinates axis (2d xy)
 * and normalizes (see normalize())
 */
void LeafRandomParameter::createLeafRadialGeometry(std::vector<double> phi, std::vector<double> l, int N) {
    if (phi.size() > 0 && (phi.size() == l.size())) {
        if (leafGeometryPhi.size() != phi.size()) { // createLeafRadialGeometry was called outside of the readXML function
            leafGeometryPhi = phi;
            leafGeometryX = l;
        }
        leafGeometry.resize(N);
        auto y_ = Function::linspace(0., leafLength(), N);
        for (int i = 0; i < N; i++) {
            std::vector<double> x = intersections(y_[i], phi, l);
            std::sort(x.begin(), x.end());
            leafGeometry.at(i) = x;
        }
        normalizeLeafNodes();
    } else {
        std::cout << "LeafRandomParameter::createLeafRadialGeometry: Warning! parametrisation vectors y and l are empty or differ in size\n";
    }
}

/**
 * resamples incoming leaf geometry
 */
void LeafRandomParameter::createLeafGeometry(std::vector<double> y, std::vector<double> l, int N) {
    leafGeometry.clear(); // needed because we use push_back() later on
    if (y.size() > 0 && (y.size() == l.size())) {
        if (leafGeometryPhi.size() != y.size()) { // createLeafRadialGeometry was called outside of the readXML function
            leafGeometryPhi = y;
            leafGeometryX = l;
        }
        double midy = leafMid();
        leafGeometry.resize(N);
        auto y_ = Function::linspace(-midy, leafLength() - midy, N);
        for (int i = 0; i < N; i++) {
            leafGeometry.at(i).push_back(Function::interp1(y_[i], y, l));
        }
        normalizeLeafNodes();
    } else {
        std::cout << "LeafRandomParameter::createLeafGeometry: Warning! parametrisation vectors y and l are empty or differ in size\n";
    }
}

/**
 *  normalizes points to obtain a leaf area of 1, assuming a length of 1
 */
void LeafRandomParameter::normalizeLeafNodes() {
    double s = 0.;
    for (int i = 0; i < leafGeometry.size(); i++) {
        auto g = leafGeometry.at(i);
        for (auto g_ : g) {
            s += g_;
        }
    }
    s = 2 * s / leafGeometry.size(); // leaf area (leafGeometry describes only half a leaf)
    for (int i = 0; i < leafGeometry.size(); i++) {
        auto &g = leafGeometry.at(i);
        for (auto &g_ : g) {
            g_ = g_ / s;
        }
    }
}

/**
 * returns the intersection of a horizontal line at y-coordinate with the leaf geometry
 */
std::vector<double> LeafRandomParameter::intersections(double y, std::vector<double> phi, std::vector<double> l) {
    int N = 1000; // high resolution, since we just use nearest neighbor to find the zero
    double midy = leafMid();
    std::vector<double> ix = std::vector<double>();
    bool below = true;
    for (int i = 0; i < N; i++) {
        double p = (double)i / (N - 1) * M_PI - M_PI / 2.; // [-pi/2, pi/2]
        double l_ = Function::interp1(p, phi, l);
        if (below) {
            if (l_ * sin(p) + midy >= y) {
                below = false;
                ix.push_back(l_ * cos(p));
            }
        } else {
            if (l_ * sin(p) + midy <= y) {
                below = true;
                ix.push_back(l_ * cos(p));
            }
        }
    }
    return ix;
}

} // end namespace CPlantBox
