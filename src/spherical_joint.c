// SPDX-FileCopyrightText: 2025 Erin Catto
// SPDX-License-Identifier: MIT

#include "body.h"
#include "core.h"
#include "joint.h"
#include "math_internal.h"
#include "physics_world.h"
#include "solver.h"
#include "solver_set.h"
#include "recording.h"

// needed for dll export
#include "box3d/box3d.h"

void b3SphericalJoint_EnableConeLimit( b3JointId jointId, bool enableLimit )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableConeLimit, jointId, enableLimit );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableLimit != base->sphericalJoint.enableConeLimit )
	{
		base->sphericalJoint.swingImpulse = 0.0f;
	}
	base->sphericalJoint.enableConeLimit = enableLimit;
}

bool b3SphericalJoint_IsConeLimitEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableConeLimit;
}

float b3SphericalJoint_GetConeLimit( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.coneAngle;
}

void b3SphericalJoint_SetConeLimit( b3JointId jointId, float angleRadians )
{
	B3_ASSERT( b3IsValidFloat( angleRadians ) && 0 <= angleRadians && angleRadians <= 0.5f * B3_PI );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetConeLimit, jointId, angleRadians );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.coneAngle = angleRadians;
}

float b3SphericalJoint_GetConeAngle( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	b3WorldTransform transformA = b3GetBodyTransform( world, base->bodyIdA );
	b3WorldTransform transformB = b3GetBodyTransform( world, base->bodyIdB );

	b3Quat quatA = b3MulQuat( transformA.q, base->localFrameA.q );
	b3Quat quatB = b3MulQuat( transformB.q, base->localFrameB.q );

	if ( b3DotQuat( quatA, quatB ) < 0.0f )
	{
		// this keeps the swing angle in the range [0, pi]
		quatB = b3NegateQuat( quatB );
	}

	b3Quat relQ = b3InvMulQuat( quatA, quatB );

	return b3GetSwingAngle( relQ );
}

void b3SphericalJoint_EnableTwistLimit( b3JointId jointId, bool enableLimit )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableTwistLimit, jointId, enableLimit );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableLimit != base->sphericalJoint.enableTwistLimit )
	{
		base->sphericalJoint.lowerTwistImpulse = 0.0f;
		base->sphericalJoint.upperTwistImpulse = 0.0f;
	}
	base->sphericalJoint.enableTwistLimit = enableLimit;
}

bool b3SphericalJoint_IsTwistLimitEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableTwistLimit;
}

float b3SphericalJoint_GetLowerTwistLimit( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.lowerTwistAngle;
}

float b3SphericalJoint_GetUpperTwistLimit( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.upperTwistAngle;
}

void b3SphericalJoint_SetTwistLimits( b3JointId jointId, float lowerLimitRadians, float upperLimitRadians )
{
	B3_ASSERT( b3IsValidFloat( lowerLimitRadians ) && b3IsValidFloat( upperLimitRadians ) );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetTwistLimits, jointId, lowerLimitRadians, upperLimitRadians );

	float lowerAngle = b3MinFloat( lowerLimitRadians, upperLimitRadians );
	float upperAngle = b3MaxFloat( lowerLimitRadians, upperLimitRadians );

	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.lowerTwistAngle = b3ClampFloat( lowerAngle, -0.99f * B3_PI, 0.99f * B3_PI );
	base->sphericalJoint.upperTwistAngle = b3ClampFloat( upperAngle, -0.99f * B3_PI, 0.99f * B3_PI );
}

float b3SphericalJoint_GetTwistAngle( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	b3WorldTransform transformA = b3GetBodyTransform( world, base->bodyIdA );
	b3WorldTransform transformB = b3GetBodyTransform( world, base->bodyIdB );

	b3Quat quatA = b3MulQuat( transformA.q, base->localFrameA.q );
	b3Quat quatB = b3MulQuat( transformB.q, base->localFrameB.q );

	if ( b3DotQuat( quatA, quatB ) < 0.0f )
	{
		// this keeps the twist angle in the range [-pi, pi]
		quatB = b3NegateQuat( quatB );
	}

	b3Quat relQ = b3InvMulQuat( quatA, quatB );

	return b3GetTwistAngle( relQ );
}

void b3SphericalJoint_EnableSpring( b3JointId jointId, bool enableSpring )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableSpring, jointId, enableSpring );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableSpring != base->sphericalJoint.enableSpring )
	{
		base->sphericalJoint.springImpulse = b3Vec3_zero;
	}
	base->sphericalJoint.enableSpring = enableSpring;
}

bool b3SphericalJoint_IsSpringEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableSpring;
}

void b3SphericalJoint_SetTargetRotation( b3JointId jointId, b3Quat targetRotation )
{
	B3_ASSERT( b3IsValidQuat( targetRotation ) );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetTargetRotation, jointId, targetRotation );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.targetRotation = targetRotation;
}

b3Quat b3SphericalJoint_GetTargetRotation( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.targetRotation;
}

void b3SphericalJoint_SetSpringHertz( b3JointId jointId, float hertz )
{
	B3_ASSERT( b3IsValidFloat( hertz ) && hertz >= 0.0f );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetSpringHertz, jointId, hertz );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.hertz = hertz;
}

float b3SphericalJoint_GetSpringHertz( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.hertz;
}

void b3SphericalJoint_SetSpringDampingRatio( b3JointId jointId, float dampingRatio )
{
	B3_ASSERT( b3IsValidFloat( dampingRatio ) && dampingRatio >= 0.0f );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetSpringDampingRatio, jointId, dampingRatio );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.dampingRatio = dampingRatio;
}

void b3SphericalJoint_SetMaxSpringTorque( b3JointId jointId, float torque )
{
	B3_ASSERT( b3IsValidFloat( torque ) && torque >= 0.0f );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.maxSpringTorque = torque;
}

void b3SphericalJoint_SetSpringInertia( b3JointId jointId, float inertia )
{
	B3_ASSERT( b3IsValidFloat( inertia ) && inertia >= 0.0f );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.springInertia = inertia;
	base->sphericalJoint.springInertiaAxes = (b3Vec3){ inertia, inertia, inertia };
}

void b3SphericalJoint_SetSpringInertiaAxes( b3JointId jointId, b3Vec3 inertia )
{
	B3_ASSERT( b3IsValidVec3( inertia ) && inertia.x >= 0.0f && inertia.y >= 0.0f && inertia.z >= 0.0f );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.springInertia = b3MaxFloat( inertia.x, b3MaxFloat( inertia.y, inertia.z ) );
	base->sphericalJoint.springInertiaAxes = inertia;
}

void b3SphericalJoint_SetSpringTargetVelocity( b3JointId jointId, b3Vec3 velocity )
{
	B3_ASSERT( b3IsValidVec3( velocity ) );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.springTargetVelocity = velocity;
	base->sphericalJoint.hasSpringTargetVelocity = velocity.x != 0.0f || velocity.y != 0.0f || velocity.z != 0.0f;
}

void b3SphericalJoint_SetSpringFeedForward( b3JointId jointId, b3Vec3 torque )
{
	B3_ASSERT( b3IsValidVec3( torque ) );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.springFeedForward = torque;
	base->sphericalJoint.hasSpringFeedForward = torque.x != 0.0f || torque.y != 0.0f || torque.z != 0.0f;
}

void b3SphericalJoint_SetSpringTorqueSpeedSlope( b3JointId jointId, float slope )
{
	B3_ASSERT( b3IsValidFloat( slope ) && slope >= 0.0f );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.springTorqueSpeedSlope = slope;
}

void b3SphericalJoint_SetSpringSpeedLimit( b3JointId jointId, float maxSpeed, float speedTorqueGradient )
{
	B3_ASSERT( b3IsValidFloat( maxSpeed ) && maxSpeed >= 0.0f && b3IsValidFloat( speedTorqueGradient ) && speedTorqueGradient >= 0.0f );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.springMaxSpeed = maxSpeed;
	base->sphericalJoint.springSpeedTorqueGradient = speedTorqueGradient;
}

float b3SphericalJoint_GetSpringInertia( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.springInertia;
}

b3SphericalJointTorques b3SphericalJoint_GetTorques( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	b3SphericalJoint* joint = &base->sphericalJoint;
	b3SphericalJointTorques t;
	t.spring = b3MulSV( world->inv_h, joint->springImpulse );
	t.motor = b3MulSV( world->inv_h, joint->motorImpulse );
	t.drive = b3MulSV( world->inv_h, joint->driveImpulse );
	b3Vec3 limit = b3MulSV( -joint->swingImpulse, joint->swingAxis );
	t.limit = b3MulSV( world->inv_h, b3MulAdd( limit, joint->lowerTwistImpulse - joint->upperTwistImpulse, joint->twistJacobian ) );
	return t;
}

float b3SphericalJoint_GetSpringDampingRatio( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.dampingRatio;
}

void b3SphericalJoint_EnableMotor( b3JointId jointId, bool enableMotor )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableMotor, jointId, enableMotor );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	if ( enableMotor != base->sphericalJoint.enableMotor )
	{
		base->sphericalJoint.motorImpulse = b3Vec3_zero;
	}
	base->sphericalJoint.enableMotor = enableMotor;
}

void b3SphericalJoint_EnableDrive( b3JointId jointId, bool enableDrive )
{
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointEnableDrive, jointId, enableDrive );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.enableDrive = enableDrive;
	base->sphericalJoint.driveImpulse = b3Vec3_zero;
}

bool b3SphericalJoint_IsDriveEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableDrive;
}

void b3SphericalJoint_SetDriveTarget( b3JointId jointId, b3Quat target, b3Vec3 targetVelocity )
{
	B3_ASSERT( b3IsValidQuat( target ) );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetDriveTarget, jointId, target, targetVelocity );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.driveTarget = target;
	base->sphericalJoint.driveTargetVelocity = targetVelocity;
}

void b3SphericalJoint_SetDriveGains( b3JointId jointId, b3Vec3 kp, b3Vec3 kd, float maxTorque )
{
	B3_ASSERT( maxTorque >= 0.0f );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetDriveGains, jointId, kp, kd, maxTorque );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.driveKp = kp;
	base->sphericalJoint.driveKd = kd;
	base->sphericalJoint.driveMaxTorque = maxTorque;
}

b3Vec3 b3SphericalJoint_GetDriveTorque( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return b3MulSV( world->inv_h, base->sphericalJoint.driveImpulse );
}

b3Vec3 b3ComputeSphericalDriveTorque( b3Quat relQ, b3Vec3 relW, b3Quat target, b3Vec3 targetVelocity, b3Vec3 kp, b3Vec3 kd, float maxTorque,
									  float h, b3Matrix3 invInertiaA )
{
	// e = Log( target relQ^-1 ): the rotation (frame A) taking the current relative rotation to the target, shortest branch
	b3Quat d = b3MulQuat( target, b3Conjugate( relQ ) );
	if ( d.s < 0.0f )
	{
		d = b3NegateQuat( d );
	}
	float sinHalf = b3Length( d.v );
	b3Vec3 e = sinHalf > 1.0e-6f ? b3MulSV( 2.0f * b3Atan2( sinHalf, d.s ) / sinHalf, d.v ) : b3MulSV( 2.0f, d.v );
	b3Vec3 dw = b3Sub( relW, targetVelocity );
	b3Vec3 tau = { kp.x * e.x - kd.x * dw.x - h * kp.x * relW.x, kp.y * e.y - kd.y * dw.y - h * kp.y * relW.y,
				   kp.z * e.z - kd.z * dw.z - h * kp.z * relW.z };
	if ( h > 0.0f )
	{
		// stable PD: (1 + h G Minv) tau = rhs, G = Kd + h Kp (row i of h G Minv is h g_i Minv row i; b3Matrix3 is column-major)
		b3Vec3 g = { kd.x + h * kp.x, kd.y + h * kp.y, kd.z + h * kp.z };
		b3Matrix3 a;
		a.cx = (b3Vec3){ 1.0f + h * g.x * invInertiaA.cx.x, h * g.y * invInertiaA.cx.y, h * g.z * invInertiaA.cx.z };
		a.cy = (b3Vec3){ h * g.x * invInertiaA.cy.x, 1.0f + h * g.y * invInertiaA.cy.y, h * g.z * invInertiaA.cy.z };
		a.cz = (b3Vec3){ h * g.x * invInertiaA.cz.x, h * g.y * invInertiaA.cz.y, 1.0f + h * g.z * invInertiaA.cz.z };
		tau = b3MulMV( b3InvertMatrix( a ), tau );
	}
	float len = b3Length( tau );
	if ( maxTorque > 0.0f && len > maxTorque )
	{
		tau = b3MulSV( maxTorque / len, tau );
	}
	return tau;
}

bool b3SphericalJoint_IsMotorEnabled( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.enableMotor;
}

void b3SphericalJoint_SetMotorVelocity( b3JointId jointId, b3Vec3 motorVelocity )
{
	B3_ASSERT( b3IsValidVec3( motorVelocity ) );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetMotorVelocity, jointId, motorVelocity );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.motorVelocity = motorVelocity;
}

b3Vec3 b3SphericalJoint_GetMotorVelocity( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.motorVelocity;
}

void b3SphericalJoint_SetMaxMotorTorque( b3JointId jointId, float maxForce )
{
	B3_ASSERT( b3IsValidFloat( maxForce ) && maxForce >= 0.0f );
	b3World* world = b3GetWorld( jointId.world0 );
	B3_REC( world, SphericalJointSetMaxMotorTorque, jointId, maxForce );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	base->sphericalJoint.maxMotorTorque = maxForce;
}

float b3SphericalJoint_GetMaxMotorTorque( b3JointId jointId )
{
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return base->sphericalJoint.maxMotorTorque;
}

b3Vec3 b3SphericalJoint_GetMotorTorque( b3JointId jointId )
{
	b3World* world = b3GetWorld( jointId.world0 );
	b3JointSim* base = b3GetJointSimCheckType( jointId, b3_sphericalJoint );
	return b3MulSV( world->inv_h, base->sphericalJoint.motorImpulse );
}

b3Vec3 b3GetSphericalJointForce( b3World* world, b3JointSim* base )
{
	b3Vec3 force = b3MulSV( world->inv_h, base->sphericalJoint.linearImpulse );
	return force;
}

b3Vec3 b3GetSphericalJointTorque( b3World* world, b3JointSim* base )
{
	b3WorldTransform xfA = b3GetBodyTransform( world, base->bodyIdA );
	b3WorldTransform xfB = b3GetBodyTransform( world, base->bodyIdB );
	b3Quat qA = b3MulQuat( xfA.q, base->localFrameA.q );
	b3Quat qB = b3MulQuat( xfB.q, base->localFrameB.q );

	// Cone axis is the z-axis of body A.
	b3Vec3 coneAxis = b3RotateVector( qA, b3Vec3_axisZ );
	b3Vec3 twistAxis = b3RotateVector( qB, b3Vec3_axisZ );
	b3SphericalJoint* joint = &base->sphericalJoint;
	b3Vec3 swingAxis = joint->enableEllipseLimit ? joint->swingAxis : b3Normalize( b3Cross( coneAxis, twistAxis ) );

	b3Vec3 impulse = b3Add( joint->springImpulse, joint->motorImpulse );
	impulse = b3MulAdd( impulse, joint->lowerTwistImpulse - joint->upperTwistImpulse, twistAxis );
	impulse = b3MulAdd( impulse, joint->swingImpulse, swingAxis );
	b3Vec3 torque = b3MulSV( world->inv_h, impulse );
	return torque;
}

// Elliptical swing limit (LIONant). With d = relQ * z (frame B's z in frame A), theta = the swing angle and phi = atan2(d.y, d.x), the
// swing vector is s = theta * a with a = (-sin phi, cos phi) (the axis of the shortest rotation z -> d). The limit is f(s) <= 1 with
// f = |E (s - c)|, E = diag(1/rx, 1/ry). The separation is C = (1 - f) / |grad f| (radians, > 0 inside), first order exact at the
// boundary. For a relative angular velocity w (frame A): dtheta/dt = w . e_phi and the arc along phi moves at -w . e_theta, so
// ds/dt = a (w . e_phi) - b (theta / sin theta) (w . e_theta) with b = (-cos phi, -sin phi). Hence dC/dt = -w . J where, with
// n = grad f / |grad f| (2D), J = (n.a) e_phi + (n.b) (theta / sin theta) (cos theta b, sin theta). For a circle centred at 0, J is
// Box3D's cone swing axis and C its cone separation. Returns J in frame A.
// Continuity: a swing pushed through 180 deg (a knee bent to 150 deg pressed further by the floor) flips the principal swing vector to
// the other side (s -> -s): the limit would see the joint far past the opposite end and throw it. Of the two vectors for the same
// direction (theta a and (theta - 2 pi) a) the one nearer the last solved swing is taken, and remembered.
b3Vec3 b3SphericalEllipseLimit( b3Quat relQ, b3SphericalJoint* joint, float* separation )
{
	b3Vec3 d = b3RotateVector( relQ, b3Vec3_axisZ );
	float sinT = sqrtf( d.x * d.x + d.y * d.y );
	float cosT = d.z;
	float theta = b3Atan2( sinT, cosT );

	// a = e_phi (x, y), b = d a / d phi; at theta = 0 any phi works (J reduces to n)
	float ax = 0.0f, ay = 1.0f;
	if ( sinT > 1.0e-7f )
	{
		ax = -d.y / sinT;
		ay = d.x / sinT;
	}
	float bx = -ay, by = ax;

	if ( theta > 0.5f * B3_PI )
	{
		float alt = theta - 2.0f * B3_PI;
		float d0x = theta * ax - joint->lastSwingX, d0y = theta * ay - joint->lastSwingY;
		float d1x = alt * ax - joint->lastSwingX, d1y = alt * ay - joint->lastSwingY;
		if ( d1x * d1x + d1y * d1y < d0x * d0x + d0y * d0y )
		{
			theta = alt;
		}
	}
	float sx = theta * ax, sy = theta * ay;
	joint->lastSwingX = sx;
	joint->lastSwingY = sy;
	float ex = ( sx - joint->ellipseCenterX ) / joint->ellipseRadiusX;
	float ey = ( sy - joint->ellipseCenterY ) / joint->ellipseRadiusY;
	float f = sqrtf( ex * ex + ey * ey );

	// grad f = (ex / rx, ey / ry) / f
	float gx = ex / joint->ellipseRadiusX, gy = ey / joint->ellipseRadiusY;
	float g = sqrtf( gx * gx + gy * gy );
	if ( f < 1.0e-6f || g < 1.0e-12f )
	{
		// at the centre: far inside, any direction
		*separation = 1.0f / b3MaxFloat( 1.0f / joint->ellipseRadiusX, 1.0f / joint->ellipseRadiusY );
		return (b3Vec3){ ax, ay, 0.0f };
	}

	float nx = gx / g, ny = gy / g;
	*separation = ( 1.0f - f ) * f / g;

	float ratio = b3AbsFloat( theta ) < 1.0e-4f ? 1.0f : theta / b3MaxFloat( sinT, 1.0e-4f );

	float na = nx * ax + ny * ay;
	float nb = nx * bx + ny * by;
	float k = nb * ratio;
	return (b3Vec3){ na * ax + k * cosT * bx, na * ay + k * cosT * by, k * sinT };
}

// Point-to-point constraint
// C = p2 - p1
// Cdot = v2 - v1
//      = v2 + cross(w2, r2) - v1 - cross(w1, r1)
// J = [-I r1_skew I -r2_skew ]
// K = J * invM * transpose(J)
// transpose(skew(r)) = -skew(r)
// K = diag(1/m1 + 1/m2) - r1_skew * invI1 * r1_skew - r2_skew * invI2 * r2_skew

// r_skew = R * skew(r_local) * RT
// invI = R * invI_local * RT
// r_skew * invI * r_skew = R * skew(r_local) * RT * R * invI_local * RT * R * r_skew * RT
//                        = R * ( skew(r_local) * invI_local * skew(r_local) ) * RT

void b3PrepareSphericalJoint( b3JointSim* base, b3StepContext* context )
{
	B3_ASSERT( base->type == b3_sphericalJoint );

	b3World* world = context->world;

	b3Body* bodyA = b3Array_Get( world->bodies, base->bodyIdA  );
	b3Body* bodyB = b3Array_Get( world->bodies, base->bodyIdB  );

	B3_ASSERT( bodyA->setIndex == b3_awakeSet || bodyB->setIndex == b3_awakeSet );
	b3SolverSet* setA = b3Array_Get( world->solverSets, bodyA->setIndex  );
	b3SolverSet* setB = b3Array_Get( world->solverSets, bodyB->setIndex  );

	int localIndexA = bodyA->localIndex;
	int localIndexB = bodyB->localIndex;

	b3BodySim* bodySimA = b3Array_Get( setA->bodySims, localIndexA  );
	b3BodySim* bodySimB = b3Array_Get( setB->bodySims, localIndexB  );

	base->invMassA = bodySimA->invMass;
	base->invMassB = bodySimB->invMass;
	base->invIA = bodySimA->invInertiaWorld;
	base->invIB = bodySimB->invInertiaWorld;
	b3ConditionJointMass( world, base );

	b3Matrix3 invInertiaSum = b3AddMM( base->invIA, base->invIB );
	base->fixedRotation = b3Det( invInertiaSum ) < 1000.0f * FLT_MIN;

	b3SphericalJoint* joint = &base->sphericalJoint;
	joint->indexA = bodyA->setIndex == b3_awakeSet ? localIndexA : B3_NULL_INDEX;
	joint->indexB = bodyB->setIndex == b3_awakeSet ? localIndexB : B3_NULL_INDEX;

	// Compute joint anchor frames with world space rotation, relative to center of mass
	joint->frameA.q = b3MulQuat( bodySimA->transform.q, base->localFrameA.q );
	joint->frameA.p = b3RotateVector( bodySimA->transform.q, b3Sub( base->localFrameA.p, bodySimA->localCenter ) );
	joint->frameB.q = b3MulQuat( bodySimB->transform.q, base->localFrameB.q );
	joint->frameB.p = b3RotateVector( bodySimB->transform.q, b3Sub( base->localFrameB.p, bodySimB->localCenter ) );

	joint->deltaCenter = b3SubPos( bodySimB->center, bodySimA->center );

	// Cone axis is the z-axis of body A.
	b3Vec3 coneAxis = b3RotateVector( joint->frameA.q, b3Vec3_axisZ );

	// Twist axis is the z-axis of body B.
	b3Vec3 twistAxis = b3RotateVector( joint->frameB.q, b3Vec3_axisZ );

	if ( joint->enableEllipseLimit )
	{
		float c;
		b3Vec3 axis = b3RotateVector( joint->frameA.q,
									   b3SphericalEllipseLimit( b3InvMulQuat( joint->frameA.q, joint->frameB.q ), joint, &c ) );
		float k = b3Dot( axis, b3MulMV( invInertiaSum, axis ) );
		joint->swingMass = k > 0.0f ? 1.0f / k : 0.0f;
		joint->swingAxis = axis;
	}
	else if ( joint->enableConeLimit )
	{
		// Swing axis may be zero
		b3Vec3 swingAxis = b3Normalize( b3Cross( coneAxis, twistAxis ) );
		float k = b3Dot( swingAxis, b3MulMV( invInertiaSum, swingAxis ) );
		joint->swingMass = k > 0.0f ? 1.0f / k : 0.0f;
		joint->swingAxis = swingAxis;
	}

	if ( joint->enableTwistLimit )
	{
		b3Quat relQ = b3InvMulQuat( joint->frameA.q, joint->frameB.q );
		float tanThetaOver2 = sqrtf( ( relQ.v.x * relQ.v.x + relQ.v.y * relQ.v.y ) / ( relQ.v.z * relQ.v.z + relQ.s * relQ.s ) );

		// todo verify this Jacobian using a finite difference, unit test?
		b3Vec3 swingAxis = b3Normalize( b3Cross( coneAxis, twistAxis ) );
		b3Vec3 perpAxis = b3Cross( swingAxis, coneAxis );
		b3Vec3 twistJacobian = b3MulAdd( coneAxis, tanThetaOver2, perpAxis );
		float k = b3Dot( twistJacobian, b3MulMV( invInertiaSum, twistJacobian ) );
		joint->twistMass = k > 0.0f ? 1.0f / k : 0.0f;
		joint->twistJacobian = twistJacobian;
	}

	if ( base->fixedRotation == false )
	{
		joint->rotationMass = b3InvertMatrix( invInertiaSum );
	}
	else
	{
		joint->rotationMass = b3Mat3_zero;
	}

	joint->springSoftness = b3MakeSoft( joint->hertz, joint->dampingRatio, context->h );
	if ( joint->springInertia > 0.0f && joint->hertz > 0.0f && base->fixedRotation == false )
	{
		// xLION (PhysX force drive): stiffness k = I w^2 and damping c = 2 z I w in N m, I the spring inertia (the chain the joint
		// moves), solved implicitly against the pair's real inertia: impulse = -M (cdot + h k gamma C + gamma acc),
		// gamma = 1 / (h (c + h k)), M = (invI_A + invI_B + gamma)^-1. With I = the pair's rotation mass this is b3MakeSoft.
		// Per axis of joint frame A (z: the twist axis): gamma_i and the bias rate h k_i gamma_i, rotated to world. An axis with no inertia
		// has no spring (gamma huge: that row of M vanishes).
		float omega = 2.0f * B3_PI * joint->hertz;
		float inertia[3] = { joint->springInertiaAxes.x, joint->springInertiaAxes.y, joint->springInertiaAxes.z };
		float gamma[3], rate[3];
		for ( int i = 0; i < 3; ++i )
		{
			float k = inertia[i] * omega * omega, c = 2.0f * joint->dampingRatio * inertia[i] * omega;
			gamma[i] = inertia[i] > 0.0f ? 1.0f / ( context->h * ( c + context->h * k ) ) : 1.0e8f;
			rate[i] = inertia[i] > 0.0f ? context->h * k * gamma[i] : 0.0f;
		}
		b3Matrix3 r = b3MakeMatrixFromQuat( joint->frameA.q );
		b3Matrix3 g = { b3MulSV( gamma[0], r.cx ), b3MulSV( gamma[1], r.cy ), b3MulSV( gamma[2], r.cz ) };
		b3Matrix3 b = { b3MulSV( rate[0], r.cx ), b3MulSV( rate[1], r.cy ), b3MulSV( rate[2], r.cz ) };
		joint->springGamma = b3MulMM( g, b3Transpose( r ) );
		joint->springBias = b3MulMM( b, b3Transpose( r ) );
		joint->springMass = b3InvertMatrix( b3AddMM( invInertiaSum, joint->springGamma ) );
	}
	if ( joint->maxSpringTorque > 0.0f ) // (a lowered cap must not re-apply the old impulse at warm start)
	{
		float length = b3Length( joint->springImpulse ), maxImpulse = joint->maxSpringTorque * context->h;
		if ( length > maxImpulse )
		{
			joint->springImpulse = b3MulSV( maxImpulse / length, joint->springImpulse );
		}
	}

	if ( context->enableWarmStarting == false )
	{
		joint->linearImpulse = b3Vec3_zero;
		joint->motorImpulse = b3Vec3_zero;
		joint->springImpulse = b3Vec3_zero;
		joint->swingImpulse = 0.0f;
		joint->lowerTwistImpulse = 0.0f;
		joint->upperTwistImpulse = 0.0f;
	}
}

void b3WarmStartSphericalJoint( b3JointSim* base, b3StepContext* context )
{
	B3_ASSERT( base->type == b3_sphericalJoint );

	float mA = base->invMassA;
	float mB = base->invMassB;
	b3Matrix3 iA = base->invIA;
	b3Matrix3 iB = base->invIB;

	// dummy state for static bodies
	b3BodyState dummyState = b3_identityBodyState;

	b3SphericalJoint* joint = &base->sphericalJoint;

	b3BodyState* stateA = joint->indexA == B3_NULL_INDEX ? &dummyState : context->states + joint->indexA;
	b3BodyState* stateB = joint->indexB == B3_NULL_INDEX ? &dummyState : context->states + joint->indexB;

	b3Vec3 vA = stateA->linearVelocity;
	b3Vec3 wA = stateA->angularVelocity;
	b3Vec3 vB = stateB->linearVelocity;
	b3Vec3 wB = stateB->angularVelocity;

	b3Vec3 rA = b3RotateVector( stateA->deltaRotation, joint->frameA.p );
	b3Vec3 rB = b3RotateVector( stateB->deltaRotation, joint->frameB.p );

	b3Vec3 angularImpulse = b3Add( joint->springImpulse, joint->motorImpulse );
	angularImpulse = b3MulSub( angularImpulse, joint->swingImpulse, joint->swingAxis );
	angularImpulse = b3MulAdd( angularImpulse, joint->lowerTwistImpulse - joint->upperTwistImpulse, joint->twistJacobian );

	vA = b3MulSub( vA, mA, joint->linearImpulse );
	wA = b3Sub( wA, b3MulMV( iA, b3Add( b3Cross( rA, joint->linearImpulse ), angularImpulse ) ) );

	vB = b3MulAdd( vB, mB, joint->linearImpulse );
	wB = b3Add( wB, b3MulMV( iB, b3Add( b3Cross( rB, joint->linearImpulse ), angularImpulse ) ) );

	if ( stateA->flags & b3_dynamicFlag )
	{
		stateA->linearVelocity = vA;
		stateA->angularVelocity = wA;
	}

	if ( stateB->flags & b3_dynamicFlag )
	{
		stateB->linearVelocity = vB;
		stateB->angularVelocity = wB;
	}
}

void b3SolveSphericalJoint( b3JointSim* base, b3StepContext* context, bool useBias )
{
	float mA = base->invMassA;
	float mB = base->invMassB;
	b3Matrix3 iA = base->invIA;
	b3Matrix3 iB = base->invIB;

	// dummy state for static bodies
	b3BodyState dummyState = b3_identityBodyState;

	b3SphericalJoint* joint = &base->sphericalJoint;
	b3BodyState* stateA = joint->indexA == B3_NULL_INDEX ? &dummyState : context->states + joint->indexA;
	b3BodyState* stateB = joint->indexB == B3_NULL_INDEX ? &dummyState : context->states + joint->indexB;

	b3Vec3 vA = stateA->linearVelocity;
	b3Vec3 wA = stateA->angularVelocity;
	b3Vec3 vB = stateB->linearVelocity;
	b3Vec3 wB = stateB->angularVelocity;

	bool fixedRotation = base->fixedRotation;
	b3Quat quatA = b3MulQuat( stateA->deltaRotation, joint->frameA.q );
	b3Quat quatB = b3MulQuat( stateB->deltaRotation, joint->frameB.q );

	b3Quat relQ = b3InvMulQuat( quatA, quatB );

	if ( fixedRotation == false &&
		 ( joint->enableSpring || joint->enableMotor || joint->enableTwistLimit || joint->enableConeLimit ||
		   joint->enableEllipseLimit || joint->enableDrive ) )
	{
		b3Matrix3 invInertiaSum = b3AddMM( iA, iB );
		b3Vec3 cdot = b3Sub( wB, wA );
		b3Vec3 angularImpulse = b3Vec3_zero;

		// Explicit drive (R118): once per sub-step (the biased pass), from the sub-step's start state, before the constraints
		if ( joint->enableDrive && useBias )
		{
			b3Matrix3 rA = b3MakeMatrixFromQuat( quatA );
			b3Matrix3 invInertiaA = b3MulMM( b3Transpose( rA ), b3MulMM( invInertiaSum, rA ) );
			b3Vec3 tau = b3ComputeSphericalDriveTorque( relQ, b3InvRotateVector( quatA, cdot ), joint->driveTarget, joint->driveTargetVelocity,
														joint->driveKp, joint->driveKd, joint->driveMaxTorque, context->h, invInertiaA );
			b3Vec3 impulse = b3MulSV( context->h, b3RotateVector( quatA, tau ) );
			joint->driveImpulse = impulse;
			cdot = b3Add( cdot, b3MulMV( invInertiaSum, impulse ) );
			angularImpulse = b3Add( angularImpulse, impulse );
		}

		// Solve spring
		if ( joint->enableSpring )
		{
			// Rotation constraint error
			b3Vec3 deltaRotation = b3DeltaQuatToRotation( relQ, joint->targetRotation );
			b3Vec3 c = b3Neg( b3RotateVector( quatA, deltaRotation ) );

			b3Vec3 bias = joint->springInertia > 0.0f ? b3MulMV( joint->springBias, c ) : b3MulSV( joint->springSoftness.biasRate, c );
			if ( joint->hasSpringTargetVelocity )
			{
				// xLION (PhysX drive velocity): the damper pulls toward the target's relative spin, not toward rest
				bias = b3Sub( bias, b3RotateVector( quatA, joint->springTargetVelocity ) );
			}
			float massScale = joint->springSoftness.massScale;
			float impulseScale = joint->springSoftness.impulseScale;
			if ( joint->hasSpringFeedForward )
			{
				// xLION (PhysX joint force / gravity compensation): a constant torque inside the spring's implicit row (so inside its cap):
				// impulse = -M (cdot + bias + gamma (acc - h tau)); the legacy spring's gamma is invI_sum impulseScale / massScale
				b3Vec3 ff = b3MulSV( context->h, b3RotateVector( quatA, joint->springFeedForward ) );
				if ( joint->springInertia > 0.0f )
				{
					bias = b3Sub( bias, b3MulMV( joint->springGamma, ff ) );
				}
				else if ( massScale > 0.0f )
				{
					bias = b3MulSub( bias, impulseScale / massScale, b3MulMV( invInertiaSum, ff ) );
				}
			}

			b3Vec3 impulse;
			if ( joint->springInertia > 0.0f )
			{
				impulse = b3Neg( b3MulMV( joint->springMass, b3Add( b3Add( cdot, bias ), b3MulMV( joint->springGamma, joint->springImpulse ) ) ) );
			}
			else
			{
				impulse = b3MulSub( b3MulSV( -massScale, b3MulMV( joint->rotationMass, b3Add( cdot, bias ) ) ), impulseScale,
									joint->springImpulse );
			}
			if ( joint->maxSpringTorque > 0.0f )
			{
				b3Vec3 newImpulse = b3Add( joint->springImpulse, impulse );
				float maxTorque = joint->maxSpringTorque;
				if ( joint->springTorqueSpeedSlope > 0.0f )
				{
					// xLION (PhysX performance envelope): a muscle gives less torque the faster the joint turns
					maxTorque = b3MaxFloat( 0.0f, maxTorque - joint->springTorqueSpeedSlope * b3Length( b3Sub( wB, wA ) ) );
				}
				float length = b3Length( newImpulse ), maxImpulse = maxTorque * context->h;
				if ( length > maxImpulse )
				{
					newImpulse = b3MulSV( maxImpulse / length, newImpulse );
				}
				impulse = b3Sub( newImpulse, joint->springImpulse );
			}
			if ( joint->springMaxSpeed > 0.0f )
			{
				// xLION (PhysX performance envelope, speed half): past maxSpeed - gradient |torque| the spring withdraws its own push
				// along the relative spin u (its accumulated impulse, warm start included) down to zero - it never brakes for the limit
				// (approximate in a chain, as the hinge's)
				b3Vec3 newImpulse = b3Add( joint->springImpulse, impulse );
				b3Vec3 v = b3Add( cdot, b3MulMV( invInertiaSum, impulse ) );
				float speed = b3Length( v );
				float limit = b3MaxFloat( 0.0f, joint->springMaxSpeed - joint->springSpeedTorqueGradient * b3Length( newImpulse ) / context->h );
				if ( speed > limit && speed > 0.0f )
				{
					b3Vec3 u = b3MulSV( 1.0f / speed, v );
					float k = b3Dot( u, b3MulMV( invInertiaSum, u ) ), push = b3Dot( u, newImpulse );
					float mass = k > 0.0f ? 1.0f / k : 0.0f;
					if ( mass > 0.0f && push > 0.0f )
					{
						impulse = b3MulSub( impulse, b3MinFloat( ( speed - limit ) * mass, push ), u );
					}
				}
			}
			joint->springImpulse = b3Add( joint->springImpulse, impulse );

			cdot = b3Add( cdot, b3MulMV( invInertiaSum, impulse ) );
			angularImpulse = b3Add( angularImpulse, impulse );
		}

		if ( joint->enableMotor )
		{
			// todo it might be more accurate to have the motor velocity in frameA due to sub-stepping.
			b3Vec3 lambda = b3Neg( b3MulMV( joint->rotationMass, b3Sub( cdot, joint->motorVelocity ) ) );
			b3Vec3 newImpulse = b3Add( joint->motorImpulse, lambda );
			float length = b3Length( newImpulse );
			float maxImpulse = joint->maxMotorTorque * context->h;
			if ( length > maxImpulse )
			{
				newImpulse = b3MulSV( maxImpulse / length, newImpulse );
			}

			lambda = b3Sub( newImpulse, joint->motorImpulse );
			joint->motorImpulse = newImpulse;

			cdot = b3Add( cdot, b3MulMV( invInertiaSum, lambda ) );
			angularImpulse = b3Add( angularImpulse, lambda );
		}

		if ( joint->enableTwistLimit )
		{
			float twistAngle = b3GetTwistAngle( relQ );

			// todo does an updated twist axis help?

			b3Vec3 twistJacobian = joint->twistJacobian;
			float twistMass = joint->twistMass;
			if ( joint->enableEllipseLimit )
			{
				// LIONant: with the elliptical swing the twist is limited at any swing (no 90 deg cone keeps it small), where the twist
				// Jacobian turns fast (its swing part is tan(swing / 2)): recomputed every sub-step from relQ, like the ellipse's axis.
				// twist = 2 atan2(z, w) and relQ' = 1/2 w_A relQ give d twist / dt = w_A . ((w x + z y... see below) / (z^2 + w^2))
				// J_A = ((w y + z x) / (z^2 + w^2), (z y - w x) / (z^2 + w^2), 1); the twist is undefined at a 180 deg swing (z = w = 0)
				float zw = relQ.v.z * relQ.v.z + relQ.s * relQ.s;
				if ( zw < 1.0e-6f )
				{
					twistMass = 0.0f;
				}
				else
				{
					b3Vec3 jacA = { ( relQ.s * relQ.v.y + relQ.v.z * relQ.v.x ) / zw, ( relQ.v.z * relQ.v.y - relQ.s * relQ.v.x ) / zw, 1.0f };
					twistJacobian = b3RotateVector( quatA, jacA );
					float k = b3Dot( twistJacobian, b3MulMV( invInertiaSum, twistJacobian ) );
					twistMass = k > 0.0f ? 1.0f / k : 0.0f;
				}
				joint->twistJacobian = twistJacobian;
			}
			b3Vec3 twistResponse = b3MulMV( invInertiaSum, twistJacobian );

			// Lower limit
			{
				float c = twistAngle - joint->lowerTwistAngle;
				float bias = 0.0f;
				float massScale = 1.0f;
				float impulseScale = 0.0f;
				if ( c > 0.0f )
				{
					// speculation
					bias = c * context->inv_h;
				}
				else if ( useBias )
				{
					bias = base->constraintSoftness.biasRate * c;
					massScale = base->constraintSoftness.massScale;
					impulseScale = base->constraintSoftness.impulseScale;
				}

				float twistCdot = b3Dot( cdot, twistJacobian );
				float oldImpulse = joint->lowerTwistImpulse;
				float deltaImpulse =
					b3MaxFloat( -massScale * twistMass * ( twistCdot + bias ) - impulseScale * oldImpulse, -oldImpulse );
				joint->lowerTwistImpulse = oldImpulse + deltaImpulse;

				cdot = b3MulAdd( cdot, deltaImpulse, twistResponse );
				angularImpulse = b3MulAdd( angularImpulse, deltaImpulse, twistJacobian );
			}

			// Upper limit
			{
				float c = joint->upperTwistAngle - twistAngle;
				float bias = 0.0f;
				float massScale = 1.0f;
				float impulseScale = 0.0f;
				if ( c > 0.0f )
				{
					// speculation
					bias = c * context->inv_h;
				}
				else if ( useBias )
				{
					bias = base->constraintSoftness.biasRate * c;
					massScale = base->constraintSoftness.massScale;
					impulseScale = base->constraintSoftness.impulseScale;
				}

				// sign flipped on Cdot
				float twistCdot = -b3Dot( cdot, twistJacobian );
				float oldImpulse = joint->upperTwistImpulse;
				float deltaImpulse =
					b3MaxFloat( -massScale * twistMass * ( twistCdot + bias ) - impulseScale * oldImpulse, -oldImpulse );
				joint->upperTwistImpulse = oldImpulse + deltaImpulse;

				// sign flipped on applied impulse
				cdot = b3MulSub( cdot, deltaImpulse, twistResponse );
				angularImpulse = b3MulSub( angularImpulse, deltaImpulse, twistJacobian );
			}
		}

		if ( joint->enableEllipseLimit )
		{
			// the normal follows the boundary: axis and mass recomputed every sub-step (one-sided, solved like the cone below)
			float c;
			b3Vec3 swingAxis = b3RotateVector(
				quatA, b3SphericalEllipseLimit( relQ, joint, &c ) );
			float k = b3Dot( swingAxis, b3MulMV( invInertiaSum, swingAxis ) );
			float swingMass = k > 0.0f ? 1.0f / k : 0.0f;
			joint->swingAxis = swingAxis;

			float bias = 0.0f;
			float massScale = 1.0f;
			float impulseScale = 0.0f;
			if ( c > 0.0f )
			{
				// speculation
				bias = c * context->inv_h;
			}
			else if ( useBias )
			{
				bias = base->constraintSoftness.biasRate * c;
				massScale = base->constraintSoftness.massScale;
				impulseScale = base->constraintSoftness.impulseScale;
			}

			float swingCdot = -b3Dot( cdot, swingAxis );
			float oldImpulse = joint->swingImpulse;
			float deltaImpulse =
				b3MaxFloat( -massScale * swingMass * ( swingCdot + bias ) - impulseScale * oldImpulse, -oldImpulse );
			joint->swingImpulse = oldImpulse + deltaImpulse;

			angularImpulse = b3MulSub( angularImpulse, deltaImpulse, swingAxis );
		}
		else if ( joint->enableConeLimit )
		{
			float swingAngle = b3GetSwingAngle( relQ );

			// todo does an updated swing axis help?
			// b3Vec3 axisA = b3RotateVector( quatA, b3Vec3_axisZ );
			// b3Vec3 axisB = b3RotateVector( quatB, b3Vec3_axisZ );
			// b3Vec3 swingAxis = b3Normalize( b3Cross( axisA, axisB ) );
			// joint->swingAxis = swingAxis;

			b3Vec3 swingAxis = joint->swingAxis;

			float c = joint->coneAngle - swingAngle;
			float bias = 0.0f;
			float massScale = 1.0f;
			float impulseScale = 0.0f;
			if ( c > 0.0f )
			{
				// speculation
				bias = c * context->inv_h;
			}
			else if ( useBias )
			{
				bias = base->constraintSoftness.biasRate * c;
				massScale = base->constraintSoftness.massScale;
				impulseScale = base->constraintSoftness.impulseScale;
			}

			// sign flipped on Cdot
			float swingCdot = -b3Dot( cdot, swingAxis );
			float oldImpulse = joint->swingImpulse;
			float deltaImpulse =
				b3MaxFloat( -massScale * joint->swingMass * ( swingCdot + bias ) - impulseScale * oldImpulse, -oldImpulse );
			joint->swingImpulse = oldImpulse + deltaImpulse;

			// sign flipped on applied impulse
			angularImpulse = b3MulSub( angularImpulse, deltaImpulse, swingAxis );
		}

		wA = b3Sub( wA, b3MulMV( iA, angularImpulse ) );
		wB = b3Add( wB, b3MulMV( iB, angularImpulse ) );
	}

	// Solve point-to-point constraint
	{
		b3Vec3 rA = b3RotateVector( stateA->deltaRotation, joint->frameA.p );
		b3Vec3 rB = b3RotateVector( stateB->deltaRotation, joint->frameB.p );

		b3Vec3 cdot = b3Sub( b3Sub( b3Add( vB, b3Cross( wB, rB ) ), vA ), b3Cross( wA, rA ) );

		b3Vec3 bias = b3Vec3_zero;
		float massScale = 1.0f;
		float impulseScale = 0.0f;
		if ( useBias )
		{
			b3Vec3 dcA = stateA->deltaPosition;
			b3Vec3 dcB = stateB->deltaPosition;

			b3Vec3 separation = b3Add( b3Sub( dcB, dcA ), b3Sub( rB, rA ) );
			separation = b3Add( separation, joint->deltaCenter );

			bias = b3MulSV( base->constraintSoftness.biasRate, separation );
			massScale = base->constraintSoftness.massScale;
			impulseScale = base->constraintSoftness.impulseScale;
		}

		b3Vec3 b = b3SolvePointConstraint( mA, mB, base->invIA, base->invIB, rA, rB, b3Add( cdot, bias ) );

		b3Vec3 impulse = b3MulSub( b3MulSV( -massScale, b ), impulseScale, joint->linearImpulse );
		joint->linearImpulse = b3Add( joint->linearImpulse, impulse );

		vA = b3MulSub( vA, mA, impulse );
		wA = b3Sub( wA, b3MulMV( iA, b3Cross( rA, impulse ) ) );
		vB = b3MulAdd( vB, mB, impulse );
		wB = b3Add( wB, b3MulMV( iB, b3Cross( rB, impulse ) ) );
	}

	if ( stateA->flags & b3_dynamicFlag )
	{
		stateA->linearVelocity = vA;
		stateA->angularVelocity = wA;
	}

	if ( stateB->flags & b3_dynamicFlag )
	{
		stateB->linearVelocity = vB;
		stateB->angularVelocity = wB;
	}
}

void b3DrawSphericalJoint( b3DebugDraw* draw, b3JointSim* base, b3WorldTransform transformA, b3WorldTransform transformB, float scale )
{
	b3WorldTransform frameA = b3MulWorldTransforms( transformA, base->localFrameA );

	float length1 = 0.1f * scale;
	draw->DrawSegmentFcn( frameA.p, b3OffsetPos( frameA.p, b3MulSV( length1, b3RotateVector( frameA.q, b3Vec3_axisX ) ) ), b3_colorRed,
						  draw->context );
	draw->DrawSegmentFcn( frameA.p, b3OffsetPos( frameA.p, b3MulSV( length1, b3RotateVector( frameA.q, b3Vec3_axisY ) ) ), b3_colorGreen,
						  draw->context );
	draw->DrawSegmentFcn( frameA.p, b3OffsetPos( frameA.p, b3MulSV( length1, b3RotateVector( frameA.q, b3Vec3_axisZ ) ) ), b3_colorBlue,
						  draw->context );

	b3WorldTransform frameB = b3MulWorldTransforms( transformB, base->localFrameB );

	float length2 = 0.2f * scale;
	draw->DrawSegmentFcn( frameB.p, b3OffsetPos( frameB.p, b3MulSV( length2, b3RotateVector( frameB.q, b3Vec3_axisZ ) ) ), b3_colorOrange,
						  draw->context );

	b3SphericalJoint* joint = &base->sphericalJoint;
	enum { kSliceCount = 16 };

	// Twist limit
	if ( joint->enableTwistLimit )
	{
		b3Quat quatA = frameA.q;
		b3Quat quatB = frameB.q;

		if ( b3DotQuat( quatA, quatB ) < 0.0f )
		{
			// this keeps the twist angle in the range [-pi, pi]
			quatB = b3NegateQuat( quatB );
		}

		b3Quat relQ = b3InvMulQuat( quatA, quatB );

		const float wedgeRadius = 0.1f * scale;
		for ( int index = 0; index < kSliceCount; ++index )
		{
			float t1 = (float)( index + 0 ) / kSliceCount;
			float alpha1 = ( 1.0f - t1 ) * joint->lowerTwistAngle + t1 * joint->upperTwistAngle;
			float t2 = (float)( index + 1 ) / kSliceCount;
			float alpha2 = ( 1.0f - t2 ) * joint->lowerTwistAngle + t2 * joint->upperTwistAngle;

			b3Vec3 vertex1 = { wedgeRadius * b3Cos( alpha1 ), wedgeRadius * b3Sin( alpha1 ), 0.0f };
			b3Vec3 vertex2 = { wedgeRadius * b3Cos( alpha2 ), wedgeRadius * b3Sin( alpha2 ), 0.0f };

			if ( index == 0 )
			{
				draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, vertex1 ), b3_colorCyan, draw->context );
			}

			if ( index == kSliceCount - 1 )
			{
				draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, vertex2 ), frameA.p, b3_colorCyan, draw->context );
			}
			draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, vertex1 ), b3TransformWorldPoint( frameA, vertex2 ), b3_colorCyan,
								  draw->context );
		}

		float twistAngle = b3GetTwistAngle( relQ );
		b3Vec3 p2 = { wedgeRadius * b3Cos( twistAngle ), wedgeRadius * b3Sin( twistAngle ), 0.0f };
		draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, p2 ), b3_colorYellow, draw->context );
	}

	// Elliptical swing limit: frame B's z directions on the boundary
	if ( joint->enableEllipseLimit )
	{
		const float radius = 0.1f * scale;
		b3Vec3 previous = b3Vec3_zero;
		for ( int index = 0; index <= 2 * kSliceCount; ++index )
		{
			float t = 2.0f * index / ( 2 * kSliceCount ) * B3_PI;
			float sx = joint->ellipseCenterX + joint->ellipseRadiusX * b3Cos( t );
			float sy = joint->ellipseCenterY + joint->ellipseRadiusY * b3Sin( t );
			float theta = sqrtf( sx * sx + sy * sy );
			float s = theta > 1.0e-6f ? b3Sin( theta ) / theta : 1.0f;

			// rotate z about (sx, sy, 0) / theta by theta: (sy, -sx) sin(theta) / theta + z cos(theta)
			b3Vec3 vertex = { radius * s * sy, -radius * s * sx, radius * b3Cos( theta ) };
			if ( index > 0 )
			{
				draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, previous ), b3TransformWorldPoint( frameA, vertex ), b3_colorCyan,
									  draw->context );
			}
			if ( index % 4 == 0 )
			{
				draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, vertex ), b3_colorCyan, draw->context );
			}
			previous = vertex;
		}
	}
	else if ( joint->enableConeLimit )
	{
		const float radius = 0.1f * scale;
		float coneRadius = radius * b3Sin( joint->coneAngle );
		float coneHeight = radius * b3Cos( joint->coneAngle );

		for ( int index = 0; index < kSliceCount; ++index )
		{
			float phi1 = 2.0f * ( index + 0 ) / kSliceCount * B3_PI;
			float phi2 = 2.0f * ( index + 1 ) / kSliceCount * B3_PI;

			b3Vec3 vertex1 = { coneRadius * b3Cos( phi1 ), coneRadius * b3Sin( phi1 ), coneHeight };
			b3Vec3 vertex2 = { coneRadius * b3Cos( phi2 ), coneRadius * b3Sin( phi2 ), coneHeight };

			draw->DrawSegmentFcn( frameA.p, b3TransformWorldPoint( frameA, vertex1 ), b3_colorCyan, draw->context );
			draw->DrawSegmentFcn( b3TransformWorldPoint( frameA, vertex1 ), b3TransformWorldPoint( frameA, vertex2 ), b3_colorCyan,
								  draw->context );
		}
	}
}
